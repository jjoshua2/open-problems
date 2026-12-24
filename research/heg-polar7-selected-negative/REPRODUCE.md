# Reproduce numerical negative tests

CPU only, Python NumPy/SciPy and g++ (C++17). Sparse matrices and parent amplitudes are generated on demand, not included. The exact previously selected basis additions are compressed separately to preserve the actual selection even if platform-specific floating-point tie ordering varies.

    g++ -O3 -std=c++17 build_polar.cpp -o build_polar
    ./build_polar 36
    python ritz_polar.py 36
    python reproduce_parents.py
    g++ -O3 -std=c++17 build_selected_polar.cpp -o build_selected_polar
    ./build_selected_polar 36
    python ritz_polar.py 36
    g++ -O3 -std=c++17 build_selected15000.cpp -o build_selected15000
    ./build_selected15000 36
    python ritz_polar.py 36
    cp extras_polar.txt extras_15000.txt
    python reproduce_parents.py adapt
    g++ -O3 -std=c++17 build_adapt.cpp -o build_adapt
    ./build_adapt 36 extras_15000.txt
    python ritz_adapt.py 36

The logs are the actual numerical screening outputs. No exact arithmetic certificate was run because none cleared the required two-standard-error comparison. Source is exploratory trial-generation code, not a proof of an exact ground state.
