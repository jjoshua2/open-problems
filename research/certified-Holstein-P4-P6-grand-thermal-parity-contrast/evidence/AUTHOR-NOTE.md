# Exact retrospective PASS — grand-canonical thermal charge-parity contrast, actual Holstein P4 spinful and P6 spinless
Independent author derivation/replay from Dreamer checkpoint /agent_notes/dreamer_runs/heartbeat/2027-01-01/02-35-49Z.md. No new solver, target matrix, wavefunction, candidate, reservation or external write. Latest remote research-index0c523fa884584b0064a84af47628656e483902fb verified git ls-remote. Compared previous9d45dae4... to latest117 changed paths: P6 staircase evidence and unrelated claims, no matching finite grand thermal charge parity proof. Prior path/claim/ledger scans cover related thermal, parity, GC, fixed-N Kubo and charge staircases; prior full oscillator charge parity support in other sizes/TDL and fixed-N4 Kubo are not this finite grand ensemble. Registered immutable P4 even hull result research/certified-Holstein-P4-even-grand-charge-staircase/RESULT.md blobc572f263eb95f9cc1c90327799730a2e5112d95f (historical commit14c3accc744935c905595a24c87705a50d0f6a9d; manifest1846b5fdb448c51462966dfa628ac25ffafa7709bedd5ed9b0034a2e79ce22ed), P6 sequential hull research/certified-Holstein-P6-spinless-sequential-grand-charge-staircase/RESULT.md blob73789413fc06a5fc9949a3318813ce9019680e0a (historical f9c62da12acb64c50d8305c33694ba9ba75d92b9; manifest8002c5323218dbc9cf1070898f8e115d38942e458fc5316430fdee9cc1425c19). Current fixed-N2+2 response packet research/certified-Holstein-P4-retrospective-thermal-charge-spin-Kubo/README.md blobd078ff9c19b930104a1e37f0f019cf74de26ea0b explicitly fixed population, hence cannot establish grand charge parity. Earlier tV finite thermal proof uses finite electronic-only Fock dimension, not a valid oscillator trace tail substitute. Independent full retrospective re-evaluation required before registration.
## Literal source, canonical bounds and central excitation margins
Fresh official main and pin8f93cdc52874c5da118c520485f6ce9b5d2eda16 both exact byte hashes: data/Holstein/chain_4_P_e4_w4_g2.json df64642fe15619252f1adb2942a7502f4156b4dc, spinful periodic4 t1 ω4 g2 U0, catalog fixed2+2; data/Holstein/chain_6_P_f3_w1_g1.5.json 331226c334a704341beebb4e10f3acb8eef4ec42, spinless periodic6 t=ω=1 g=3/2, catalog fixed3. In contrast here all N and all spin magnetic weights (P4), same actual periodic seam for every auxiliary N (P6 even-N P not catalogue AP), unshifted +g n coupling, no zero point, total energies/t and βt=t/(kBT)≥50. H_mu=H−μN. Entire oscillator Fock, no cut.
P4 canonical source-specific N2/3 and PH peer eb8506cde1a1a63d918a8a593b74f0de3cffd073, ground N4 strongest M18 proof f3c11babe84784b331b9d471fb8a36f6dd9a6727. Full N2 and N3 spin minima represented by fixed1+1 /2+1, N4 full by fixed2+2 through SU2; no restricting thermal magnetic degeneracy. Prior N1 lower−3 by free T≥−2 and n²=1 complete square, N7=E1−12 by PH. At μ/t=−2 grand ground N4 by certified hull; E4 upper−10.291988663597 gives U_g4=−2.291988663597. Odd canonical lower N1−3, N3−7.658781581532, N5−11.658781581532, N7−15. Direct exact relative gap inequalities E_N+2N−U_g4 ≥1.291988663597 for N1/7 and .633207082065 for N3/5, hence every odd state ≥.633t above actual grand minimum. Using direct endpoint lower and central upper avoids combining a lower margin at an unknown true crossing. Use slightly weakened fixed .633 for thermal bound.
P6 prior N1 independent33065edff195d41bf16e87e90e2513cb24805f7d, N2 independent6e19b2df60c56f5cba7f2e8d2c49b73b345ea876, N3 M20 full canonical ground d86becc73d82943acf2b39f08518496c77b4941b with result9a8cf405517b65cbf6d1314ba7203f91acb3c042; prior PH and extremes in published hull. At μ/t=−9/4 grand ground N3 by strict hull; E3 upper−8.584423625423 gives U_g6=−1.834423625423. Other canonical lowers N0=0, N1−3.1469, N2−6, N4−10.5, N5−12.1469, N6−13.5. Direct E_N+(9/4)N−U_g6 ≥1.834423625423 for N0/6, .937523625423 for N1/5, .334423625423 for N2/4, so all N≠3 (thus all even) ≥.3344t above grand minimum. No exact central energy equality, only lower gaps from certified canonical endpoints.
## Full trace-class min-max proof, not exponential operator monotonicity
For each number configuration define shifted bosons b_i+g n_i/ω. These are a joint displacement of the oscillator factor conditional on the electronic number basis, implemented by a finite direct sum of Weyl displacement unitaries on full oscillator Hilbert. The unitary commutes with total N and its parity, so the shifted number operator restricted to any selected number subspace is unitarily equivalent to plain ω Σ_i b_i†b_i times electronic identity dimension D. Complete square exactly:
H_mu=T+ωΣ_i(b_i†+g n_i/ω)(b_i+g n_i/ω)−(g²/ω)Σ_i n_i²−μN.
P4 at μ=−2 remaining onsite term Σ(2n_i−n_i²)≥0 for n_i=0,1,2. P6 at μ=−9/4 it vanishes exactly since n_i²=n_i for spinless occupancy. Free manybody kinetic minimum over full electronic Fock is −4t in both models: actual periodic4 one-body spectrum −2,0,0,2 per spin, two negative levels total; P6 periodic6 one-body spectrum −2,−1,−1,1,1,2, three negative levels total. Filling all negative orbitals gives exact global operator floor and hence floor on every restriction, independent of conditional phonon displacement. Thus quadratic-form H_mu≥ displaced free oscillator−4t with both compact resolvent; H_mu confining oscillator plus infinitesimal number-form bounded linear density and finite electronic sector, selfadjoint lower form. Minmax of ordered eigenvalues on each invariant unwanted N subspace gives λ_i(H_mu)≥λ_i(free oscillator−4t). This is eigenvalue-by-eigenvalue comparison, not the false noncommuting exponential operator monotonicity. All spectral trace sums finite since free number comparison has polynomial shell multiplicities and exponential decay. In each unwanted restriction the same canonical gap lower also holds for EVERY eigenvalue. With true grand ground energy E_g≤U_g, relative ordered eigenvalues therefore ≥max(gap, ω n−4−U_g), multiplicity at comparison shell n exactly D*C(n+L−1,L−1). Relative partition denominator Tr exp(−β(H_mu−E_g))≥1 due actual attained ground. Unwanted probability=relative trace of its invariant subspace divided by this denominator, hence ≤ its relative trace. All spin states counted in D, no 2+1/fixed-M thermal miscount, no use of ground multiplicity beyond ≥1, and no projection of physical states onto oscillator shells: n is only ordered comparison index.
P4 D=Σ_{N odd}C(8,N)=128, L=4. n0 multiplicity D, gap>.633 ⇒ low contribution <D exp(−.633βt). For n≥1 use ω n−4−U_g4 >4(n−1)+2.29 (in t). First shell n1 multiplicity4D, successive multiplicity ratio (n+4)/(n+1)≤5/2 and energy lower grows 4 per shell. Hence for βt≥50 tail ratio ≤(5/2)e^(−200)<1/2 (e^200>201). Whole high tail <8D exp(−2.29 βt).
P6 D_even=Σ_{N even}C(6,N)=32; D_other=64−C(6,3)=44; L=6. For n≤2 total multiplicity D(1+6+21)=28D, canonical gap>.3344 ⇒ low contribution <28D exp(−.3344βt). For n≥3 comparator ω n−4−U_g6 > (n−3)+.8344. First shell n3 multiplicity56D, successive ratio (n+6)/(n+1)≤9/4 and exp penalty e^(−βt)≤e^(−50)<1/51, so ratio<1/2. Whole high tail <112D exp(−.8344βt). All infinitely many oscillator excitations included; ratio bound and low-term monotonic exponential envelope uniform on 0<T/t≤.020, no assumed monotonicity of actual probability or thermal phase. Full PH symmetry at respective centers −2 and −9/4 maps H_mu unitarily to itself (constants cancel), N→8−N and 6−N. Trace invariant, exact means thermal ⟨N⟩=4 and3 respectively for every positive T; nonzero variance not excluded. This thermal measurement constraint distinct from mean and from prior zero-T staircase.
## Exact arithmetic and quantitative results
At βt≥50, positive finite Taylor lower sums n=0..65,180,42,85 respectively prove e^(31.65)>5×10^13, e^110>10^40, e^(16.72)>18,000,000, e^41>10^17 (all exact rational cross products, e^114.5 stronger than e^110 and e^41.72 stronger than e^41). Therefore P4 odd <128/(5×10^13)+1024/10^40 = exact 25000000000000000000000001/9765625000000000000000000000000000000 (<3×10^−12). P6 even <896/18000000+3584/10^17 =87500000063/1757812500000000 (<5×10^−5). P6 N≠3 <1232/18000000+4928/10^17 =962500000693/14062500000000000; P(N=3)>1−that =14061537499999307/14062500000000000 >.9999315555555062755555555 (99.9931%). All strict displayed conditions PASS. Exact rational caps/outward decimals and four full positive Taylor sums in actual checker output below. The central means are exact and charge measurements sharply contrast. This is finite model comparison at their own PH centers and same physical kBT/t, differing size, spin, g and ω; cannot identify a causal spin effect, Cooper binding dynamics, order/phase, spontaneous symmetry breaking, thermodynamic limit, transition temperature or new spectrum/record. No remote write.
## Self-contained actual exact arithmetic checker
Executed standalone pure BigInt JS, no I/O. Independently replay as function body (new Function(code)()); exact endpoint, PH mirror, shell counts, positive exponential terms and all display inequalities. Geometric ratio guards via positive first Taylor terms at 200,50, and high-exponent weakening verified. Negative controls analytic: do not use fixed-M degeneracy, do not truncate oscillator, do not exponentiate noncommuting form order, do not treat comparison index as actual phonon occupation, do not assert probability monotone, do not use wrong PH center or even-N catalogue AP. Full source/proof conditions above. No new target solve.
```javascript
// Exact rational endpoint + Taylor checker, standalone BigInt. All temperatures use t=1.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const F=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let g=gcd(a,b);return[a/g,b/g]};
const add=(a,b)=>F(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>F(a[0]*b[0],a[1]*b[1]),div=(a,b)=>F(a[0]*b[1],a[1]*b[0]);
const cmp=(a,b)=>{let x=a[0]*b[1]-b[0]*a[1];return x<0n?-1:x>0n?1:0};
const dec=s=>{let neg=s.startsWith("-");let [a,b=""]=s.replace(/^-/,"").split(".");return F(BigInt(a+b)*(neg?-1n:1n),10n**BigInt(b.length))};
const req=(x,msg)=>{if(!x)throw Error(msg)};
const C=(n,k)=>{let v=1n;for(let i=1n;i<=k;i++)v=v*(n-i+1n)/i;return v};
const str=a=>a[0]+"/"+a[1];
const fmt=(a,k,up=false)=>{let n=a[0]*10n**BigInt(k),q=n/a[1];if(up&&n%a[1]>0n)q++;if(!up&&n%a[1]<0n)q--;let neg=q<0n;let s=(neg?-q:q).toString().padStart(k+1,"0");return (neg?"-":"")+s.slice(0,-k)+"."+s.slice(-k)};
const p4={1:dec("-3"),3:dec("-7.658781581532"),5:dec("-11.658781581532"),7:dec("-15")};
const p6={0:dec("0"),1:dec("-3.1469"),2:dec("-6"),4:dec("-10.5"),5:dec("-12.1469"),6:dec("-13.5")};
const U4=add(dec("-10.291988663597"),F(8n)),U6=add(dec("-8.584423625423"),dec("6.75"));
const G4=Object.fromEntries(Object.entries(p4).map(([j,e])=>[j,sub(add(e,F(2n*BigInt(j))),U4)]));
const G6=Object.fromEntries(Object.entries(p6).map(([j,e])=>[j,sub(add(e,F(9n*BigInt(j),4n)),U6)]));
req(Object.values(G4).every(x=>cmp(x,dec(".633"))>0),"P4 odd gap");
req(Object.values(G6).every(x=>cmp(x,dec(".3344"))>0),"P6 other gap");
req(cmp(U4,dec("-2.29"))<0&&cmp(U6,dec("-1.8344"))<0,"comparison ground uppers");
req(cmp(G4[1],G4[7])===0&&cmp(G4[3],G4[5])===0&&cmp(G6[0],G6[6])===0&&cmp(G6[1],G6[5])===0&&cmp(G6[2],G6[4])===0,"PH mirror");
const D4=[1n,3n,5n,7n].reduce((a,n)=>a+C(8n,n),0n),D6even=[0n,2n,4n,6n].reduce((a,n)=>a+C(6n,n),0n),D6rest=2n**6n-C(6n,3n);
req(D4===128n&&D6even===32n&&D6rest===44n,"electron dimensions");
const low6=C(8n,6n);req(low6===28n&&C(8n,5n)===56n&&C(4n,3n)===4n,"shell counts");
const expcheck=(x,n,cut)=>{let a=F(1n),s=a;for(let j=1n;j<=BigInt(n);j++){a=div(mul(a,x),F(j));s=add(s,a)}req(cmp(s,F(cut))>0,"Taylor lower");return {degree:n,input:str(x),partial_sum:str(s),cut:String(cut)};};
const proofs=[expcheck(dec("31.65"),65,5n*10n**13n),expcheck(F(110n),180,10n**40n),expcheck(dec("16.72"),42,18000000n),expcheck(F(41n),85,10n**17n)];
// high-shell multiplicity ratios <=5/2 and9/4; e^x>1+x at beta omega>=200/50.
req(cmp(div(F(5n,2n),F(201n)),F(1n,2n))<0&&cmp(div(F(9n,4n),F(51n)),F(1n,2n))<0,"geometric ratio");
req(cmp(mul(F(50n),dec("2.29")),F(110n))>0&&cmp(mul(F(50n),dec(".8344")),F(41n))>0,"tail exponent");
const Q4=add(F(D4,5n*10n**13n),F(2n*4n*D4,10n**40n));
const Q6=D=>add(F(28n*D,18000000n),F(112n*D,10n**17n));
const Q6even=Q6(D6even),Q6rest=Q6(D6rest),P3=sub(F(1n),Q6rest);
req(cmp(Q4,dec(".000000000003"))<0&&cmp(Q6even,dec(".00005"))<0&&cmp(P3,dec(".999931"))>0,"display claims");
return {central_ground_uppers:[str(U4),str(U6)],gap_P4:Object.fromEntries(Object.entries(G4).map(([k,v])=>[k,str(v)])),gap_P6:Object.fromEntries(Object.entries(G6).map(([k,v])=>[k,str(v)])),dimensions:[String(D4),String(D6even),String(D6rest)],Taylor:proofs,P4_odd_cap:{fraction:str(Q4),decimal_up:fmt(Q4,35,true)},P6_even_cap:{fraction:str(Q6even),decimal_up:fmt(Q6even,25,true)},P6_not3_cap:{fraction:str(Q6rest),decimal_up:fmt(Q6rest,25,true)},P6_N3_floor:{fraction:str(P3),decimal_down:fmt(P3,25)},gates:"PASS"};
```
Actual frozen exact output:
```json
{
  "central_ground_uppers": [
    "-2291988663597/1000000000000",
    "-1834423625423/1000000000000"
  ],
  "gap_P4": {
    "1": "1291988663597/1000000000000",
    "3": "126641416413/200000000000",
    "5": "126641416413/200000000000",
    "7": "1291988663597/1000000000000"
  },
  "gap_P6": {
    "0": "1834423625423/1000000000000",
    "1": "937523625423/1000000000000",
    "2": "334423625423/1000000000000",
    "4": "334423625423/1000000000000",
    "5": "937523625423/1000000000000",
    "6": "1834423625423/1000000000000"
  },
  "dimensions": [
    "128",
    "32",
    "44"
  ],
  "Taylor": [
    {
      "degree": 65,
      "input": "633/20",
      "partial_sum": "8223612809355382567756268456690509214810370410148331276037870989883187916788991629146110078060983631515072859570917119892575877823415540003326135794345209818458635602108355957/147789074870484416557877855896559995283755987982150310391844758895013468115356876800000000000000000000000000000000000000000000000000000000000000000000000000000000",
      "cut": "50000000000000"
    },
    {
      "degree": 180,
      "input": "110/1",
      "partial_sum": "432244383316512540634118719842333318262375359701864660200273213044398531764721184878579844492336842163549717106879382908310924390174577820265717881544622507060657165884885830019785160868179195763727650928172988401958879687291008701024993975611503571634775944145187535031475797/730022674406546182738442919400467561719102323431969585245587050702053126377056265381268197390174745485702566006018607334103596756187040608851767675495093213504006835070933733697525727218029513300988689011536821462285651802220477",
      "cut": "10000000000000000000000000000000000000000"
    },
    {
      "degree": 42,
      "input": "418/25",
      "partial_sum": "5020040300096100992013194464149387244621348790877892582339465963566729053758465488885872892158601703/274981509212745128830947040425922211450385084188677113636867233026350731961429119110107421875",
      "cut": "18000000"
    },
    {
      "degree": 85,
      "input": "41/1",
      "partial_sum": "2553051949083262526173063559645344507807229743774968227673592094316385166932460015384572966892736909444932496245771375473825115110950033028963/3990119422085139623451856097930103389139920035276255720873373456170647094413698386037793355037264157081600000000000000000000",
      "cut": "100000000000000000"
    }
  ],
  "P4_odd_cap": {
    "fraction": "25000000000000000000000001/9765625000000000000000000000000000000",
    "decimal_up": "0.00000000000256000000000000000000001"
  },
  "P6_even_cap": {
    "fraction": "87500000063/1757812500000000",
    "decimal_up": "0.0000497777778136177777778"
  },
  "P6_not3_cap": {
    "fraction": "962500000693/14062500000000000",
    "decimal_up": "0.0000684444444937244444445"
  },
  "P6_N3_floor": {
    "fraction": "14061537499999307/14062500000000000",
    "decimal_down": "0.9999315555555062755555555"
  },
  "gates": "PASS"
}
```
