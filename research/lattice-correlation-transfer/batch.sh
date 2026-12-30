set -eu
mkdir -p raw
run_source() {
    name=$1
    shift
    python donors.py "$@" > "raw/$name.json" 2> "raw/$name.log"
}
if [ "$#" -eq 0 ]; then
    for job in dimer hex chain ring1 ring2 ring3 ring4 ring6 P PO square; do
        run_source "$job" "$job"
    done
else
    run_source "$@"
fi
