set -e
python prepare.py
g++ -std=c++17 -O3 -march=native dp.cpp -o dp
./dp
python final.py
