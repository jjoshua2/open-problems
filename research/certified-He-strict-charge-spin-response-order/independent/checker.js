function structured(input,proposal){const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const R=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}, A=(x,y)=>R(x[0]*y[1]+y[0]*x[1],x[1]*y[1]), M=(x,y)=>R(x[0]*y[0],x[1]*y[1]), V=(x,y)=>R(x[0]*y[1],x[1]*y[0]), neg=x=>[-x[0],x[1]], num=x=>Number(x[0])/Number(x[1]), str=x=>x.join('/');
const Z=R(0), O=R(1);const P=(...a)=>new Map(a.map(([i,j,k,c])=>[[i,j,k].join(','),Array.isArray(c)?c:R(c)])), mon=(i,j,k,c=O)=>P([i,j,k,c]), sum=(...p)=>{let m=new Map;for(let q of p)for(let [k,c]of q){let x=A(m.get(k)||Z,c);if(x[0])m.set(k,x);else m.delete(k)}return m}, mul=(...p)=>p.reduce((a,b)=>{let m=new Map;for(let[k,c]of a)for(let[l,d]of b){let j=k.split(',').map(Number),h=l.split(',').map(Number),z=j.map((v,i)=>v+h[i]).join(','),x=A(m.get(z)||Z,M(c,d));if(x[0])m.set(z,x);else m.delete(z)}return m},mon(0,0,0)), sc=(p,c)=>mul(p,mon(0,0,0,c)), der=(p,i,beta=Z)=>{let m=new Map;for(let[k,c]of p){let a=k.split(',').map(Number);if(a[i]){let z=a.slice();z[i]--;m.set(z.join(','),M(c,R(a[i])))}}return i===0?sum(m,sc(p,neg(beta))):m};
let f=[1n];for(let i=1;i<100;i++)f[i]=f[i-1]*BigInt(i);let mem=new Map;const moment=(k,b)=>{let id=k+':'+str(b);if(mem.has(id))return mem.get(id);let[i,j,l]=k.split(',').map(Number),n=i+j+l+2;if(j<0||j+l+2<=0||n<0)throw Error(k);let x=R(f[n]*b[1]**BigInt(n+1),BigInt((j+1)*(j+l+2))*b[0]**BigInt(n+1));mem.set(id,x);return x}, I=(p,b)=>{let z=Z;for(let[k,c]of p)z=A(z,M(c,moment(k,b)));return z};
let S=mon(1,0,0),T=mon(0,1,0),U=mon(0,0,1),D0=sum(mul(S,S),sc(mul(T,T),R(-1))), W=sc(mul(D0,U),R(1,4)), B=sum(mul(S,S),mul(T,T),sc(mul(U,U),R(-1))), D2=sc(mul(U,U),R(1,3)), D4=sc(mul(U,U,U,U),R(1,5)), // W cos cancellation.
one=mon(0,0,0), invu=mon(0,0,-1), cp=sc(sum(mul(S,S),sc(mul(U,U),R(-1))),R(2)), cm=sc(sum(mul(U,U),sc(mul(T,T),R(-1))),R(2)), // cp=D0(1+c), cm=D0(1-c)
Wcp=sc(mul(U,cp),R(1,4)), Wcm=sc(mul(U,cm),R(1,4)), Vw=sum(sc(mul(S,U),R(-2)),mul(W,invu)), beta=R(3,2), rate=R(3);
const basis=[one,S,U,mul(S,S),mul(S,U),mul(U,U),mul(T,T),mul(S,S,S)];
const trial=P(...JSON.parse(input).trials[0].coefficients.map(([i,j,k,c])=>[i,2*j,k,R(...c.split('/').map(BigInt))]));
const n0=I(mul(W,trial,trial),R(5)), L=R(-72593116857504900905025819n,25000000000000000000000000n), E=R(-10023011713786787238910874627172n,3451777965382951200969212793211n);

 const isqrt=n=>{if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)>>1n)<x)x=y;return x},squp=v=>{if(v[0]<0n)throw Error("sqrt");let S=10n**40n,z=isqrt(v[0]*S*S/v[1]);return R(z*z*v[1]===v[0]*S*S?z:z+1n,S)},cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],max=(a,b)=>cmp(a,b)>0n?a:b,abs=a=>a[0]<0n?neg(a):a;
 let C=10n**90n,fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
 // log2 atanh(1/3), Machin pi=16 atan(1/5)-4 atan(1/239)
 function series(n,alt){let l=0n,u=0n,p=BigInt(n),r=BigInt(n*n);for(let i=0;i<240;i++){let d=BigInt(2*i+1)*p,c=alt&&i%2?-1n:1n;if(c>0){l+=fl(C,d);u+=ce(C,d)}else{l-=ce(C,d);u-=fl(C,d)}p*=r}let d=481n*p,t=alt?ce(C,d):ce(C*r,d*(r-1n));return [l-t,u+t]}
 let la=series(5,false),lb=series(7,false),ln=[R(2n*(la[0]+lb[0]),C),R(2n*(la[1]+lb[1]),C)],a=series(2,true),b0=series(3,true),pl=4n*(a[0]+b0[0]),pu=4n*(a[1]+b0[1]),pi2=[R(pl*pl,C*C),R(pu*pu,C*C)];let MM=new Map;
 function removed(a,pow){let z=Z;for(let j=a%2?1:2;j<a;j+=2)z=A(z,R(1n,BigInt(j)**BigInt(pow)));return z}
 function angular(a,k){
 const j=a-1;
 if(k===0){let out=Z;for(let m=1;m<=j;m+=2)out=A(out,R(-1,BigInt(m)**2n));return [out,Z,R(1,8)]}
 let c=Z,l=Z;
 for(let m=0;m<Math.floor(k/2);m++)c=A(c,R(1,a+2*m));
 if(k%2){let d=j+k-1;for(let m=0;m<d;m++)c=A(c,R(m%2?-1:1,d-m));l=O}
 return [V(c,R(k)),V(l,R(k)),Z]
 }
 function Im(p,b){let v=[Z,Z,Z];for(let [key,c]of p){let[i,j,k]=key.split(",").map(Number);if(j%2||k<0||j<0||i+j+k<1)throw Error("res polynomial "+key);let n=i+j+k-1,id=key+":"+str(b);let z=MM.get(id);if(!z){let r=R(f[n]*b[1]**BigInt(n+1),b[0]**BigInt(n+1));z=angular(j+1,k).map(x=>M(x,r));MM.set(id,z)}for(let t=0;t<3;t++)v[t]=A(v[t],M(c,z[t]))}return v}
 function evalv(v){let low=v[0],up=v[0];for(let [x,c]of [[ln,v[1]],[pi2,v[2]]]){low=A(low,M(c,c[0]>=0n?x[0]:x[1]));up=A(up,M(c,c[0]>=0n?x[1]:x[0]))}return [low,up]}
 let sg=O,Q=mul(D0,U),rr1=sc(mul(sum(S,T),sum(S,T)),R(1,4)),rr2=sc(mul(sum(S,sc(T,R(-1))),sum(S,sc(T,R(-1)))),R(1,4)),r12=sc(sum(mul(S,S),mul(T,T),sc(mul(U,U),R(-2))),R(1,4));
 function bil(v,w){return sc(sum(mul(rr1,v[0],w[0]),mul(rr2,v[1],w[1]),mul(r12,sum(mul(v[0],w[1]),mul(v[1],w[0])))),R(1,12))}
 let qg=mul(Q,trial),Gv=[qg,sc(qg,sg)],Dpg=mul(W,trial,trial);
 function expUp(n){let z=O,t=O;for(let j=1;j<=300;j++){t=M(t,R(n,j));z=A(z,t)}return V(O,z)}
 function tailProb(poly,R0){let out=Z;for(let[key,c]of poly){let [i,j,k]=key.split(",").map(Number),n=i+j+k+2,t=O,ss=O;for(let a=1;a<=n;a++){t=M(t,R(5*R0,a));ss=A(ss,t)}out=A(out,M(c,M(moment(key,R(5)),ss)))}if(out[0]<0n)throw Error("tail sum");return M(out,expUp(5*R0))}
 let delta=R(1277,1000000),tails=[];for(let rad of [4,6,8,10]){let p=V(tailProb(Dpg,rad),n0),m=V(tailProb(mul(Dpg,sum(mul(S,S),sc(S,R(-2*rad)),mon(0,0,0,R(rad*rad)))),rad),n0),kap=A(A(R(-2),R(-2,rad)),neg(E));if(kap[0]<=0n)throw Error("kap");let gtail=M(A(squp(p),delta),squp(V(R(1,2),kap))),err=M(R(2),A(A(M(R(rad),delta),gtail),squp(m)));tails.push({rad,p:str(p),m:str(m),kap:str(kap),err:str(err),v:num(err)})}
 let tail=tails.map(x=>R(...x.err.split("/").map(BigInt))).reduce((a,b)=>cmp(a,b)<0n?a:b);
let Pplus=sum(...proposal.basis.map(([i,j,k,s],n)=>s===1?mon(i,j,k,R(proposal.q[n],1000000000)):new Map)),Pminus=sum(...proposal.basis.map(([i,j,k,s],n)=>s===-1?mon(i,j,k,R(proposal.q[n],1000000000)):new Map));
// Derive on individual z1,z2 coefficients, not z+/-.
function ket(F){let fs=der(F,0,beta),ft=der(F,1),fu=der(F,2);
let lap=sum(mul(Q,sum(der(fs,0,beta),der(ft,1),der(fu,2))),sc(mul(S,U,fs),R(4)),sc(mul(T,U,ft),R(-4)),sc(mul(D0,fu),R(2)),mul(S,cm,der(fs,2)),mul(T,cp,der(ft,2)));
let minus=sum(lap,mul(Q,sc(F,L)),sc(mul(S,U,F),R(8)),sc(mul(D0,F),R(-1)));
return {minus,fs,ft,fu}}
let F1=sum(Pplus,Pminus),F2=sum(Pplus,sc(Pminus,R(-1))),a1=ket(F1),a2=ket(F2);
let Fv=[sum(a1.minus,sc(mul(sum(S,sc(T,R(-1))),U,sum(a1.fs,a1.ft)),R(2)),mul(D0,sum(a1.fu,sc(a2.fu,R(-1))))),sum(a2.minus,sc(mul(sum(S,T),U,sum(a2.fs,sc(a2.ft,R(-1)))),R(2)),mul(D0,sum(a2.fu,sc(a1.fu,R(-1)))))];
let Phi=[mul(Q,F1),mul(Q,F2)],v1=Im(bil(Gv,Gv),R(5)),v2=Im(bil(Gv,Fv),R(4)),v3=Im(bil(Fv,Fv),R(3)),v=v1.map((x,i)=>A(A(x,M(R(2),v2[i])),v3[i])),iv=evalv(v),res=squp(V(iv[1],n0));
function exact(p){if(p[1][0]||p[2][0])throw Error("nonrational");return V(p[0],n0)}
let G=exact(Im(bil(Phi,Phi),R(3))),cross=exact(Im(bil(Phi,Gv),R(4))),H=A(neg(exact(Im(bil(Phi,Fv),R(3)))),M(L,G));
let b2=sum(mul(rr1,F1,F1),mul(rr2,F2,F2),sc(mul(r12,F1,F2),R(2))),ab=sum(mul(sum(rr1,r12),F1),mul(sum(rr2,r12),F2)),K=V(I(sc(mul(W,sum(mul(B,b2),sc(mul(ab,ab),R(2)))),R(1,15)),R(3)),n0);
let rerr=A(A(res,tail),M(A(E,neg(L)),squp(G))),gamma=A(R(-2132042526743n,1000000000000n),neg(E)),dual=M(R(2),A(A(M(R(2),A(cross,M(delta,squp(K)))),neg(A(H,neg(M(E,G))))),V(M(rerr,rerr),gamma)));
return {tails,residualCoeff:v.map(str),residual2:iv.map(str),residual:str(res),residualFloat:num(res),G:str(G),H:str(H),K:str(K),cross:str(cross),rerr:str(rerr),upper:str(dual),upperFloat:num(dual)}}

