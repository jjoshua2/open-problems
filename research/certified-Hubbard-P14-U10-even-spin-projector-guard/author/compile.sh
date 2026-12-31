#!/bin/bash
g++ -std=c++17 -O3 -march=native -Wall -Wextra fiber.cpp -lgmpxx -lgmp -o fiber
g++ -std=c++17 -O3 -march=native -Wall -Wextra dense.cpp -lgmpxx -lgmp -o dense
