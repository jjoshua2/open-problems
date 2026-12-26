// Node or hosted JS, exact BigInt directed fixed point.
const S=10n**256n, OUT=10n**15n, assert=(x,m)=>{if(!x)throw Error(m)};
const ceil=(a,b)=>{assert(a>=0n&&b>0n,'ceil');return (a+b-1n)/b}, U=(a,b)=>ceil(a*b,S), D=(a,b)=>a*b/S, RU=(a,b)=>ceil(a*S,b), RD=(a,b)=>a*S/b;
function sqrtU(a){let n=a*S;if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y}}
function expU(x){let k=0;while(x>S){x=ceil(x,2n);k++}let a=S,s=S;for(let j=1n;j<=180n;j++){a=ceil(a*x,S*j);s+=a} // next term / (1−1/182) < 2×
s+=2n*ceil(a*x,S*181n);while(k--)s=U(s,s);return s}
function logU(n){assert(n>=1n,'ln');let k=BigInt(n.toString(2).length-1), b=1n<<k;
function part(a,b){let x=RU(a,b),x2=U(x,x),p=x,s=0n;for(let j=1n;j<=321n;j+=2n){s+=2n*ceil(p,j);p=U(p,x2)}return s+2n*RU(p,323n*(S-x2))}
return k*part(1n,3n)+part(n-b,n+b)}
function logL(n){assert(n>=1n,'ln');let k=BigInt(n.toString(2).length-1), b=1n<<k;
function part(a,b){let x=RD(a,b),x2=D(x,x),p=x,s=0n;for(let j=1n;j<=321n;j+=2n){s+=2n*p/j;p=D(p,x2)}return s}
return k*part(1n,3n)+part(n-b,n+b)}
const choose=(n,k)=>{if(k<0||k>n)return 0n;let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n-j+1)/BigInt(j);return x};
const fac=n=>{let a=1n;for(let k=2;k<=n;k++)a*=BigInt(k);return a}, round=x=>String(x*OUT/S);
function solve(A){
 const temp=[".01",".025",".05",".075",".1",".125",".15",".2",".25",".3",".4",".5",".75","1","2","4","6","8","12","16","32"];
 let rows=[], J=2n*S/5n, abs=z=>z<0n?-z:z, max=(a,b)=>a>b?a:b;
 for(let {id,X,Y,N,U12} of A.concat([{id:"generic even square density7/8 TDL",X:0,Y:0,N:0,U12:"0"}])){
 let generic=N===0, m=generic?0:2*N-X-Y, h=generic?0:N/8, e=N-h;
 let geom=[];
 if(generic){geom=[[[3,7,1]]]}else{
  let deg=(x,y)=>(x>0)+(x+1<X)+(y>0)+(y+1<Y);
  for(let vertical=0;vertical<2;vertical++){let hist=new Map;
    for(let x=0;x<X;x++)for(let y=0;y<Y;y++)if((vertical?y:x)%2===0){
     let a=deg(x,y),b=deg(x+(vertical?0:1),y+vertical),d=Math.max(a,b)-1,l=a+b-1,key=d+','+l;hist.set(key,(hist.get(key)||0)+1)}
    assert([...hist.values()].reduce((a,b)=>a+b,0)===N/2,'matching');geom.push([...hist.entries()].map(([key,n])=>[...key.split(',').map(Number),n]))
  }
 }
 let Acoef=generic?RD(1n,14n):RD(BigInt(h-1),BigInt(2*e));
 let Bcoef=generic?RD(7n,2n):RD(BigInt(e-1),BigInt(2*h));
 // these are denominator coefficients: use upper rounding, not lower!
 Acoef=generic?RU(1n,14n):RU(BigInt(h-1),BigInt(2*e)); Bcoef=generic?RU(7n,2n):RU(BigInt(e-1),BigInt(2*h));
 let ln=generic?0n:logU(fac(N)/(fac(h)*fac(e/2)*fac(e/2)));
 let thermalRef=[];
 if(!generic){let sizes=[N/2,N/2,N/2-Y,N/2-X];assert(sizes.reduce((a,b)=>a+b,0)===m,'four matchings');
 for(let r of [1,2,3,4,6,8,12,16,24,32,48,64,96,128,256,512,1024]){
  let zlogs=sizes.map(M=>{let z=0n,p=1n;for(let j=0;j<=Math.min(M,e/2);j++){
   z+=choose(M,j)*p*choose(N-2*j,h)*choose(e-2*j,e/2-j);p*=BigInt(r-1)}
   return logU(z)});thermalRef.push([r,ceil(zlogs.reduce((a,b)=>a+b,0n),4n),logL(BigInt(r))])}}

 for(let ts of temp){
   let [a,b=""]=ts.split("."),T=(BigInt((a||"0")+b)*S)/(10n**BigInt(b.length)), beta=RU(S,T);
   let exp1=expU(beta), ep=expU(U(beta,S+4n*J));
   function coshU(xu,xl){let z=xl,n=0;while(z>S){z/=2n;n++}let x=S,sm=S;for(let i=1n;i<=180n;i++){x=x*z/(S*i);sm+=x}while(n--)sm=D(sm,sm);return ceil(expU(xu)+RU(S,sm),2n)}
   let panels=16n, ch=Array.from({length:Number(panels)},(_,i)=>coshU(ceil(beta*BigInt(i+1),panels),RD(S,T)*BigInt(i+1)/panels));
   let kappas=[], single=[];
   for(let g of geom){let total=0n,t0=0n;for(let [d,l,c] of g){
     let ed=expU(U(beta,BigInt(d)*J)), el=expU(U(beta,S+BigInt(l)*J)), rtd=sqrtU(ed);
     let area=0n;
     for(let i=1n;i<=panels;i++){let cosh=ch[Number(i-1n)];
       let den=2n*(U(ed,cosh)+U(Acoef,ep)+U(Bcoef,el));
       let v=RD(2n*S,U(cosh,den));
       let ratio=U(rtd,cosh);
       let kap=RD(v,T+ceil(U(BigInt(d)*J,ratio),2n));
       // integrated linear weight ∫_{(i-1)/p}^{i/p}(1-λ)dλ=(2p-2i+1)/(2p²).
       area+=kap*(2n*panels-2n*i+1n)/(2n*panels*panels);
       if(i===panels)t0+=BigInt(c)*(kap/2n);
     }
     total+=BigInt(c)*area;
   }kappas.push(generic?total/2n:total/BigInt(N));single.push(generic?t0/2n:t0/BigInt(N))}
   let kBath=kappas.reduce(max,0n), oldUniform=single.reduce(max,0n), old=0n, oldEntropy=0n, oldR=1;
   if(!generic){let pmax=BigInt(2*m+e)*S/4n, us=BigInt(U12)*S/10n**12n; let num=-(us+U(T,ln)+U(J,pmax));old=num>0n?num/BigInt(N):0n; for(let [r,L,lr] of thermalRef){let a=D(T,lr)/4n-J; let n0=-us-U(T,L)-(a<0n?U(-a,pmax):0n); let k0=n0>0n?n0/BigInt(N):0n;if(k0>oldEntropy){oldEntropy=k0;oldR=r}}}
   let k=max(oldEntropy,max(old,kBath)), F=4n*k, localF=2n*k;
   let M3=2144n*S, localM3=448n*S;
   let qfi=F?RD(F,sqrtU(U(T,T)+RU(M3,4n*F))):0n;
   let lq=localF?RD(localF,sqrtU(U(T,T)+RU(localM3,4n*localF))):0n;
   // historical relative-entropy permutation route, lower from weaker p (bound uses ln2 <= 0.693148).
   let r=generic?RD(7n,32n):RD(BigInt(2*h*e),BigInt(N*(N-1)));
   let C=4n*S+16n*J, p=RD(S,expU(RU(U(beta,C)+693148n*S/1000000n,r)));
   let lam=D(T,D(p,p))/16n;if(lam>S)lam=S;
   let v=p/2n; let ref=0n;
   if(v&&lam){ // sqrt(1/v) upper
      let c=RD(v,T+ceil(U(3n*J,sqrtU(RU(S,v))),2n));
      ref=D(D(c,lam),S-ceil(lam,2n))/2n;
   }
   rows.push({id,T:ts,geom,oldDimension:round(old),old:round(oldEntropy),oldR,bath:round(kBath),singlePanel:round(oldUniform),k:round(k),F:round(F),QFI:round(qfi),localF:round(localF),localQFI:round(lq),meanBondTD:round(generic?k/4n:k*BigInt(N)/BigInt(2*m)),ref:round(ref),strict:kBath*OUT/S>oldEntropy*OUT/S,rescue:oldEntropy*OUT/S===0n&&kBath*OUT/S>0n});
 }
 }
 return rows;
}

console.log(JSON.stringify(solve([{"id":"tJ/rectangular-4x8_32_O_h4_J0.4","X":4,"Y":8,"N":32,"U12":"-18575485998722"},{"id":"tJ/rectangular-6x8_48_O_h6_J0.4","X":6,"Y":8,"N":48,"U12":"-27621258669874"},{"id":"tJ/rectangular-8x10_80_O_h10_J0.4","X":8,"Y":10,"N":80,"U12":"-47008728300349"},{"id":"tJ/rectangular-8x12_96_O_h12_J0.4","X":8,"Y":12,"N":96,"U12":"-57438786747311"},{"id":"tJ/square_144_O_h18_J0.4","X":12,"Y":12,"N":144,"U12":"-86652834252267"},{"id":"tJ/square_64_O_h8_J0.4","X":8,"Y":8,"N":64,"U12":"-38048560451280"}])));
