#!/usr/bin/env python3
"""Run the commands listed in a manifest inside build/ and compare their stdout with the stored logs.

manifest line (tab separated):  id | claim | est_seconds | mode | stored_file | command
modes:
  exact      normalised output == normalised stored file (timings, wall-clock footers removed)
  subset     every non-empty normalised output line occurs in the stored file
  contains   stored_file column holds '||'-separated substrings that must appear in the output
  nsubrig    per-lambda^2 verdict lines of cert2_v6.py equal the rows of the stored nsub_rig table
  nsublog    (lam^2, N, verdict) triples of cert2_v6.py output equal those of the stored per-range log
  golden     output equals the reference file stored in certificates/ (regenerated summary tables)
  superset   every normalised line of the stored log occurs in the output (the script now prints additional lines)
             (stored_file may be several logs joined by '+', used when the stored result is split over several runs)
  file       the script writes its own log <stored_file> into the work directory; that file (deleted before the run) must equal the stored one
  run        only requires exit code 0 (no stored log with a recorded command)
  A leading 'STRICT' is implied for quick; in full mode lines starting with '~' are best-effort (failures reported, not fatal).
"""
import os, re, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILD = os.environ.get('RC_BUILD') or os.path.join(ROOT, 'build')
STORED = {}
for d, _, fs in os.walk(os.path.join(ROOT, 'certificates')):
    for f in fs: STORED[f] = os.path.join(d, f)
for f in os.listdir(os.path.join(ROOT, 'paper')) if os.path.isdir(os.path.join(ROOT, 'paper')) else []:
    STORED.setdefault(f, os.path.join(ROOT, 'paper', f))

TIME = re.compile(r'\b\d+(\.\d+)?\s*(ms|s)\b|\btime\s+\d+(\.\d+)?\b|t_build[^,}]*|"t(_[a-z]+)?": [0-9.e+-]+|\btime=\d+(\.\d+)?')
def norm(text):
    out = []
    for l in text.splitlines():
        l = l.rstrip()
        if not l.strip() or re.match(r'^(real|user|sys)\s', l): continue
        out.append(TIME.sub('<t>', l))
    return out

def check(mode, arg, out):
    o = norm(out)
    if mode == 'run': return bool(o) or True, 'rc=0'
    if mode == 'file':
        p = os.path.join(BUILD, arg)
        if not os.path.exists(p): return False, 'script did not write ' + arg
        a, b = norm(open(p).read()), norm(open(STORED[arg]).read())
        if a == b: return True, 'identical (written file)'
        d = [(x, y) for x, y in zip(a, b) if x != y][:1]
        return False, 'differs (%d vs %d lines) first: %s' % (len(a), len(b), d)
    if mode == 'contains':
        miss = [s for s in arg.split('||') if s not in out]
        return not miss, ('missing: %r' % miss) if miss else 'ok'
    if mode == 'nsubrig':
        st = [l.split()[0:3] for l in open(STORED[arg]).read().splitlines() if l.startswith('lam2=')]
        got = {}
        cur = None
        for l in out.splitlines():
            m = re.match(r'=== THEOREM lam2=(\d+): N=N_sub=(\d+)', l)
            if m: cur = int(m.group(1)); got[cur] = [m.group(2), None]
            m = re.search(r'all \d+ eigenvalues real, positive and simple: (\w+)', l)
            if m and cur is not None: got[cur][1] = m.group(1)
        bad = []
        for lam2, (n, ok) in got.items():
            row = [r for r in st if r[0] == 'lam2=%d:' % lam2]
            if not row or row[0][1] != 'N=N_sub=%s' % n or row[0][2] != ok or ok != 'True': bad.append(lam2)
        return (not bad and len(got) > 0), 'lam2 checked=%d bad=%s' % (len(got), bad)
    if mode == 'nsublog':
        def trip(text):
            res = []; cur = None
            for l in text.splitlines():
                m = re.match(r'=== THEOREM lam2=(\d+): N=N_sub=(\d+)', l)
                if m: cur = [m.group(1), m.group(2), None]; res.append(cur)
                m = re.search(r'all \d+ eigenvalues real, positive and simple: (\w+)', l)
                if m and cur: cur[2] = m.group(1)
            return [tuple(r) for r in res]
        a, b = trip(out), trip(open(STORED[arg]).read())
        return (a == b and len(a) > 0 and all(r[2] == 'True' for r in a)), '%d lam2 values, identical (N, verdict)' % len(a) if a == b else 'differs: %s vs %s' % (a, b)
    ref = norm(''.join(open(STORED[a] if a in STORED else a).read() + '\n' for a in arg.split('+')))
    if mode in ('exact', 'golden'):
        if o == ref: return True, 'identical'
        d = [(a, b) for a, b in zip(o, ref) if a != b][:1]
        return False, 'differs (%d vs %d lines) first: %s' % (len(o), len(ref), d)
    if mode == 'superset':
        os_ = set(o); miss = [l for l in ref if l not in os_]
        return (not miss), ('%d stored lines missing from output, e.g. %s' % (len(miss), miss[:1])) if miss else 'ok (output = stored log + extra lines)'
    if mode == 'subset':
        rs = set(ref); miss = [l for l in o if l not in rs]
        return (not miss and len(o) > 0), ('%d lines not in stored log, e.g. %s' % (len(miss), miss[:1])) if miss else 'ok'
    raise SystemExit('bad mode ' + mode)

def main():
    manifest = sys.argv[1]
    env = dict(os.environ)
    env['PYTHONPATH'] = os.pathsep.join(sorted(os.path.join(ROOT, 'src', d) for d in os.listdir(os.path.join(ROOT, 'src'))))
    env['PYTHONHASHSEED'] = '0'
    outdir = os.path.join(BUILD, '_out'); os.makedirs(outdir, exist_ok=True)
    only = sys.argv[2:]
    fails = 0; t00 = time.time(); rows = []
    for line in open(manifest):
        if not line.strip() or line.startswith('#'): continue
        best = line.startswith('~'); line = line.lstrip('~')
        i, claim, est, mode, arg, cmd = line.rstrip('\n').split('\t')
        if only and i not in only: continue
        t0 = time.time()
        if mode == 'file' and os.path.exists(os.path.join(BUILD, arg)): os.remove(os.path.join(BUILD, arg))
        try:
            p = subprocess.run(cmd, shell=True, cwd=BUILD, env=env, capture_output=True, text=True,
                               timeout=float(os.environ.get('RC_TIMEOUT', 36000)))
            out, rc = p.stdout, p.returncode
        except subprocess.TimeoutExpired as e:
            out, rc = (e.stdout or b'').decode() if isinstance(e.stdout, bytes) else (e.stdout or ''), 124
        open(os.path.join(outdir, i + '.out'), 'w').write(out)
        ok, msg = (False, 'exit code %d' % rc) if rc else check(mode, arg, out)
        dt = time.time() - t0
        tag = 'PASS' if ok else ('WARN' if best else 'FAIL')
        if not ok and not best: fails += 1
        print('%-4s %-14s %6.1fs  %-8s %s  [%s]' % (tag, i, dt, mode, msg, claim), flush=True)
    print('total %.0fs, %d failed' % (time.time() - t00, fails))
    sys.exit(1 if fails else 0)
main()
