#!/bin/bash
# Original singlet, two independent proposal scales at 128, fresh endpoints.
set -euo pipefail
source day/env.sh
measure base11 720300 128 --tw 1 --burn 500 --count 832 --original
measure base10 720400 128 --tw 0 --burn 500 --count 832 --original
if [[ ${1:-} == first ]]; then exit 0; fi
measure base64 720500 64 --burn 480 --count 1216 --original
measure step11 720600 128 --tw 1 --step .088 --leaps 7 --burn 580 --count 768 --original
if [[ ${1:-} == second ]]; then exit 0; fi
measure step10 720700 128 --tw 0 --step .088 --leaps 7 --burn 580 --count 768 --original
