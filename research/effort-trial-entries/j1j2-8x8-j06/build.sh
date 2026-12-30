g++ -O3 -march=x86-64-v4 -mprefer-vector-width=512 -ffast-math -fopenmp -fvisibility=hidden -fPIC -c -o fast.o fast.cpp
g++ -O3 -ffast-math -fopenmp -fPIC -c -o state2.o state2.cpp
g++ -shared -fopenmp -o libstate.so state2.o fast.o -lm
