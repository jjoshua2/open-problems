const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,F=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);if(!d)throw Error('zero');return[n/g,d/g]},p=x=>{let s=String(x);if(s.includes('/'))return F(...s.split('/'));let[a,b='']=s.split('.');return F(BigInt(a+b),10n**BigInt(b.length))},A=(a,b)=>F(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),S=(a,b)=>A(a,[-b[0],b[1]]),M=(a,b)=>F(a[0]*b[0],a[1]*b[1]),D=(a,b)=>F(a[0]*b[1],a[1]*b[0]),sq=a=>M(a,a),gt=(a,b)=>a[0]*b[1]>b[0]*a[1],min=(a,b)=>gt(a,b)?b:a,max=(a,b)=>gt(a,b)?a:b,z=F(0n),one=F(1n),two=F(2n),str=a=>a.join('/'),rd=(a,n=12)=>{let t=10n**BigInt(n),v=a[0]*t;return str(F(v/a[1]+(v%a[1]>0n?1n:0n),t))},clamp=x=>min(one,max(z,x));

function isqrt(n){if(n<0n)throw Error("sqrt");if(n<2n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const S35=10n**35n;function sr(x){return F(isqrt(x[0]*S35*S35/x[1]),S35)}
function upper(a,n=18){return p(rd(a,n))}function down(a,n=18){let d=10n**BigInt(n);return F(a[0]*d/a[1],d)}
function root(test,lo,hi){if(test(lo))throw Error("infeasible start");if(!test(hi))return hi;for(let i=0;i<85;i++){let m=D(A(lo,hi),two);if(test(m))hi=m;else lo=m}return hi}
function cosine(t,pi){if(gt(t,sq(pi)))return F(-1n);let u=one,sum=one;for(let j=1;j<=19;j++){u=D(M(u,t),F(2*j*(2*j-1)));sum=A(sum,j%2?[-u[0],u[1]]:u)}return max(F(-1n),sum)}
function solve(sel,Wstar,Waxis){let scale=10n**100n,pi=F(Waxis.pi[0],scale),sqrt2=sr(two),out=[];for(let a of sel.anchors){let N=+a.id.split("_")[1],l=F(1,N),B=A(p(sel.C),p(a.U)),rs=p(a.rs),K=p(a.K);
 const modes=W=>W.modes.map(v=>{let L=F(v.k2[0],scale),H=F(v.k2[1],scale),P=M(F(3,8),L),w=F(v.charge[0],scale);let cap=upper(root(t=>t[0]===t[1]||gt(A(D(max(K,D(M(P,sq(S(t,l))),M(t,S(one,t)))),rs),M(w,t)),B),l,one));return {h:v.h,L,H,P,w,cap}});
 let ax=modes(Waxis),st=modes(Wstar);
 function qbound(prob,v,q0){let m=M(prob,q0),h=M(prob,sq(q0));if(!gt(m,l))return z;
 if(!gt(q0,v.cap)){let den=S(v.cap,h);return gt(den,z)?D(M(v.P,sq(S(m,l))),den):null}
 if(prob[0]===prob[1]||gt(m,v.cap))return null;
 let j=S(one,prob),den=x=>S(S(x,h),D(sq(S(x,m)),j));
 // expanded derivative zero using (x-l)*(x-l)/den. q*= [2h-l+2 m(m-l)/(1-p)]/[1+2(m-l)/(1-p)].
 let t=D(M(two,S(m,l)),j),x=D(A(S(M(two,h),l),M(m,t)),A(one,t)),cand=[m,v.cap];if(!gt(m,x)&&!gt(x,v.cap))cand.push(x);let vals=cand.filter(x=>gt(den(x),z)).map(x=>D(M(v.P,sq(S(x,l))),den(x)));return vals.length?vals.reduce(min):null
 }
 function event(vs,qs){let sep=vs.map((v,i)=>{let q0=qs[i],cap=q0[0]?clamp(D(v.cap,q0)):one;if(!q0[0])return cap;return root(t=>{let k=qbound(t,v,q0);return k===null||gt(A(D(max(K,k),rs),M(v.w,M(t,q0))),B)},z,cap)});
 let cap=sep.reduce(min),charge=vs.reduce((a,v,i)=>A(a,M(v.w,qs[i])),z),bound=root(t=>{let kk=[K];for(let i=0;i<vs.length;i++)if(qs[i][0]){let b=qbound(t,vs[i],qs[i]);if(b===null)return true;kk.push(b)}return gt(A(D(kk.reduce(max),rs),M(t,charge)),B)},z,cap);return {bound,sep}}
 let qchecks=st.map((v,i)=>({h:v.h,star:rd(v.cap),axis:rd(D(A(one,A(sr(ax[i].cap),F(1,S35))),two)),cap:str(ax[i].cap)}));let events=[];
 for(let delta of sel.radii)for(let eta of sel.goodFractions)for(let gamma of sel.parityPurity){let e=p(eta),g=p(gamma),d2=sq(p(delta)),frac=M(e,max(g,D(A(one,sr(S(M(two,g),one))),two)));let aq=ax.map(v=>down(sq(max(z,S(M(frac,cosine(D(M(v.H,d2),F(3)),pi)),S(one,frac))))));let odd=st.filter(v=>v.h%2),sq0=odd.map(v=>{let ideal=sr(D(S(M(F(4),g),one),F(3))),err=D(M(v.H,d2),M(F(3),sqrt2));return down(sq(max(z,S(M(e,S(A(one,ideal),err)),one))))});let old=event(ax,aq),star=event(odd,sq0);events.push({delta,eta,gamma,old:rd(old.bound),star:rd(star.bound),final:rd(min(old.bound,star.bound)),aq:aq.map(str),sq:sq0.map(str),axisSep:old.sep.map(v=>rd(v)),starSep:star.sep.map(v=>rd(v))})}out.push({id:a.id,qchecks,events})}return out}
