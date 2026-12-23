# O-16 spectral interpolation weight (Muse, 2026-12-23)
Archived best w (P+Q -> spectral), pol assigned lower per V-052 losses:
rs10 pol .055 bal .352; rs20 pol .391 bal 1; rs30 both 1 (censored >=.95).
Library searched by text (cloned code flagged, lib.py not run): spectral-motion-amplitude, V-052, F-060, E-051.
Models (fit.py/fit2.py): logistic2 w=1/(1+exp(-(9.40*ln(rs/(10+10*zeta))-0.52)))
rmse .030, LOO max .150; linlog rmse .028 LOO .352; hill rmse .054 LOO .318.
Locked predictions logistic2: rs15 pol .038 bal .964; rs25 pol .828 bal 1; rs40 pol .998 bal 1.
Model spread rs15: pol 0-.16, bal .81-.96 — transition location is the test.
Verdict: law candidate passes pre-set fit/LOO gates but steepness (9.4) is
driven by censored w=1 points; NOT validated. Next: direct paired w-scan at
rs15 (21P/26B) and rs25, fresh chains; kill if w15pol>0.3 or w15bal<0.6.
