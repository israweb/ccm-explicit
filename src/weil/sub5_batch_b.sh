for a in "20 119 1000" "20 180 1000" "13 66 700" "13 100 700"; do set -- $a; python3 sub5_bridge.py $1 $2 $3 > sub5_log_$1_$2.log 2>&1; done
