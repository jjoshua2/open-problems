set -e
for n in 30 50; do
  for r in 2 2.4 2.8 3.2 3.6; do
    for b in ccpvqz ccpv5z; do
      python check.py "$n" "$r" "$b" weighted --full
    done
  done
done
