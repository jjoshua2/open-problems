function tvChargeBounds(data,graph){
const T=10n**12n,F=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n),U=(a,b)=>-F(-a,b),N0=BigInt(data.N0),N1=BigInt(data.N1),eps0=33n,eps0den=100000000n,eps1=37n,eps1den=1000000n,checks=[];
for(let r of data.res){let a=BigInt(r.R)*100000000n**2n,b=13n**2n*BigInt(r.N)*BigInt(r.D)**2n;if(a>=b)throw Error("resid");checks.push([String(a),String(b)])}
if(eps0**2n*570000n**2n<2n*13n**2n*1000000n**2n)throw Error("ground norm"); // δ=.57
if(eps1**2n*5000n**2n*100000000n**2n<2n*13n**2n*1000000n**2n*eps1den**2n)throw Error("first norm");
let rows=[],pc=x=>{let n=0;for(;x;x&=x-1)n++;return n},re=[1,0,-1,0],im=[0,1,0,-1],masks=0;for(let k=0;k<16;k++){let mx=0;for(let b=0;b<65536;b++)if(pc(b)===5){let x=0,y=0;for(let s=0;s<16;s++)if(b>>s&1){let p=((k%4)*(s%4)+(k>>2)*(s>>2))%4;x+=re[p];y+=im[p]}mx=Math.max(mx,x*x+y*y);masks++}let num=BigInt(data.rows[k].norm),den=16n*N0,err=2n*BigInt(mx)*eps0,ed=16n*eps0den;let L=F((num*ed-err*den)*T,den*ed),H=U((num*ed+err*den)*T,den*ed);rows.push({k,r:graph.rows[k].r,mx,L:String(L),U:String(H)})}
let w=[];for(let r=1;r<=4;r++){let a=rows.filter(x=>x.r===r),L=a.map(x=>BigInt(x.L)).reduce((x,y)=>x>y?x:y),H=a.map(x=>BigInt(x.U)).reduce((x,y)=>x<y?x:y);if(L>H)throw Error("weight");w.push({r,L:String(L),U:String(H),width:String(H-L)})}
let dot=BigInt(data.rows[10].dot),tn=dot*dot,td=16n*N0*N1;let err=25n*(eps0*eps1den+eps1*eps0den),ed=8n*eps0den*eps1den;let TL=F((tn*ed-err*td)*T,td*ed),TU=U((tn*ed+err*td)*T,td*ed),staticU=BigInt(w[3].U),staticL=BigInt(w[3].L);let fracL=F(TL*T,staticU),fracU=U(TU*T,staticL);
const Ekin=BigInt(data.K),Kerr=24n*eps0,KL=F((Ekin*eps0den-Kerr*N0)*T,N0*eps0den),KU=U((Ekin*eps0den+Kerr*N0)*T,N0*eps0den);let fsum=w.map(x=>({r:x.r,L:String(F(-KU*BigInt(x.r),32n)),U:String(U(-KL*BigInt(x.r),32n))}));
return{checks,masks,rows,w,transition:{L:String(TL),U:String(TU),fracL:String(fracL),fracU:String(fracU)},K:{L:String(KL),U:String(KU)},fsum}}
