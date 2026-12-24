# runs the lines of a queue file one after the other: NAME|options|extra
ulimit -v 4000000
while IFS='|' read -r n o k; do [ -n "$n" ] && python3 trial.py "$n" "${J:-1/2}" "${L:-6}" "$o" ${k:+"$k"}; done < $1
echo finished
