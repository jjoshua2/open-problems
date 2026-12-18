set -eu
python nodes/assemble.py
g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared nodes/native.cpp -o nodes/node.so
if [ "${1:-}" = "--cascade" ]; then
  g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared -DCASCADE nodes/native.cpp -o nodes/cascade.so
fi
python nodes/amplitude.py
g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared nodes/amp.cpp -o nodes/amp.so
python nodes/extended.py
g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared nodes/agp.cpp -o nodes/agp.so
g++ -I. -march=native -O3 -std=c++17 -fopenmp -fno-math-errno -fPIC -shared nodes/fused.cpp -o nodes/fused.so
