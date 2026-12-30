set -e
for n in 30 50; do
  for r in 3.2 3.6; do
    for b in ccpvqz ccpv5z; do
      python check.py "$n" "$r" "$b" direct --full
    done
  done
done
