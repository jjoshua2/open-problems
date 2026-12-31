#!/bin/bash
cd "$(dirname "$0")"
cat jobs.txt jobs2.txt | xargs -P 4 -L 1 bash -c 'nice -n 5 ./sse "$0" "$1" "$2" "$3" "$4" "$5" "$6" "$7" "$8" "$9" > out_${10}.txt 2> err_${10}.txt'
echo finished > done.txt
