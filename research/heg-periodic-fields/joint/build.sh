set -eu
for name in modes gaussian;do
 g++ -std=c++17 -O3 -fopenmp -fPIC -march=native -fno-math-errno -shared joint/$name.cpp -o joint/$name.so
done
python joint/deform.py
python joint/native.py
python joint/large.py
