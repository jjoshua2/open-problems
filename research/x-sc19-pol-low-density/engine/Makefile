CXXFLAGS = -O3 -march=native -ffast-math -fopenmp -std=c++17
all: train energy gain norm line crowd value matrices test
%: %.cpp geom.hpp wave.hpp full.hpp kernel.hpp curv.hpp vmc.hpp load.hpp
	g++ $(CXXFLAGS) $< -o $@
