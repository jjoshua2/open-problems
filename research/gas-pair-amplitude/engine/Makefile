CXXFLAGS = -O3 -march=native -ffast-math -fopenmp -std=c++17
all: train energy gain norm value test
%: %.cpp geom.hpp wave.hpp full.hpp curv.hpp vmc.hpp load.hpp
	g++ $(CXXFLAGS) $< -o $@
