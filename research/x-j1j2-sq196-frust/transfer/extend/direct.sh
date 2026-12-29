# Independent full-amplitude control, exactly the same signed state, no guide gates.
set -eu
for seed in 851011 851029; do
 python run.py extend/shuriken_216.npz "out/pure-shuriken_216-$seed.npz" "$seed" 1 \
   --scale .95 --quadratic .95 --burn 256 --chains 32 --steps 1536 --thin 1
done
