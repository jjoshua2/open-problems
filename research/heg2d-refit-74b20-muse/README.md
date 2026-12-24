# 74b20 further refit rounds (Muse Spark 1.3)

Own-code C evaluator/sampler for the exact-forward capped three-body layer SJB at 74e/rs20. See research-index log 2026-12-24-X-refit-74b20-rounds-muse.md. Outcome inconclusive; PR #98 untouched. Compile: gcc -O3 -march=native -ffast-math -fno-math-errno -fopenmp -o kernel20 kernel20.c -lm (needs modes20.h). Potential includes Madelung self term 0.5*N*xi, xi*L=-3.9002649.
