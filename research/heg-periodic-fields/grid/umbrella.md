# Direct check of the kinetic identity at moving nodes

[Sampler](umbrella.py) · [Displaced-density control](mixture.md) · [Plan](plan.md)

For a real trial state in scaled coordinates let $p=\psi^2$, $g=\nabla\log|\psi|$, $q=g^Tg$, $K=10^6/(2Nr_s^2)$ and $T_L=-K(\Delta\log|\psi|+q)$. The standard kinetic check averages $R=T_L-Kq$ under p. Its expectation vanishes by integration by parts with periodic products. At a simple node R has a negative inverse-square pole. A missing tail can leave a positive residual with a deceptively small empirical error.

Choose any positive c and sample

$$
 \pi_c \propto p(1+q/c)=\psi^2+|\nabla\psi|^2/c,
 \qquad W=1/(1+q/c).
$$

Then $E_p F=E_{\pi_c}(WF)/E_{\pi_c}W$. In particular

$$
 E_p R=\frac{E_{\pi_c}[W(T_L+Kc)]-Kc}{E_{\pi_c}W},
 \qquad 0\le KqW=Kc(1-W)\le Kc.
$$

The original raw identity is unchanged. At a simple node $W T_L$ tends to zero and the weighted gradient square is bounded. Singular points where both the amplitude and gradient vanish need separate analysis. This check does not prove that all remote pockets have been visited.

## Implementation

Use c = 6N for the updated D trials. A second setting c = 3N is available for the original cap128. The HMC proposal uses a tapered, clipped position-only kick. Any such kick is a volume-preserving shear. Symmetric kick and drift composition with final momentum reversal gives an involution. The accept ratio uses the entire log density $2\log|\psi|+\log(1+q/c)$ including the extra term, and the exact change in Gaussian momentum energy. A separate symmetric Gaussian position move after every trajectory also uses that target. No Hessian or differentiated force is needed to sample. The measurement uses the original Laplacian. Every run checks the reverse trajectory and the algebraic identity for WR on all draws. All ratios delete one full chain at a time. Tail contributions refer to $q>10c$ under the original p.

## Test

For the full 128/30 fluid after three local steps the primary T banks gave +17.32 ± 6.68 and +18.33 ± 5.01 µHa/e. The [twist 10](data/umbrellagridG128r30Dt10s0.json) and [twist 11](data/umbrellagridG128r30Dt11s0.json) independent umbrella residuals are −0.30 ± 7.94 and −5.40 ± 4.68. The high-gradient contributions alone are −9.07 ± 2.86 and −10.18 ± 2.03. The [other check](mixture.md) can itself see large tails. At twist 10 one shifted estimate reached −712066 and the chain error rose to 18.12. Keep both diagnostics.

The eight independent D tests cover all seven primary pooled fluid arms flagged by the raw kinetic check plus the partner twist at 128/30. None shows a two-chain-SE residual. These results support a tail explanation. The raw diagnostic can still fail in any finite ordinary run. We keep it and the bounded diagnostic in the main reports. No umbrella samples enter the primary comparison.

The same sampling density appears in the earlier [kinetic guide](../spinfit/guide.py), where the cutoff is in energy units and equals $Kc$ here. The present implementation applies that principle to capped triangular fluids with a different HMC transition and an independent symmetric position proposal.
