function rootReport(G,H){
let a=BigInt(G[0][0]),b=BigInt(G[1][1]),W=BigInt(H[1][1])*a-BigInt(H[0][0])*b;if(BigInt(G[0][1])!==0n||BigInt(H[0][1])!==b||b<=0n)throw Error('center');let f=(u,v)=>b*a*u*u-W*u*v-b*b*v*v,S=1000000000n,lo=0n,hi=1000n*S;while(hi-lo>1n){let m=(lo+hi)/2n;if(f(m,S)>=0n)hi=m;else lo=m}let d=(lo+S/2n)/S;return{root:[String(lo),String(hi)],scale:String(S),nearest:Number(d),variance:[String(b),String(a)],stiffness:[String(W),String(a*b)]}}
function poRecover(data){
let np=data.Ntiles/2,n=2*data.W,N0=BigInt(data.norm),H0=BigInt(data.local),a=N0*N0,h00=2n*N0*H0,b=null,h11=null;
function ir(x,k){let hi=1n;while(hi**BigInt(k)<=x)hi*=2n;let lo=0n;while(hi-lo>1n){let m=(hi+lo)/2n;if(m**BigInt(k)<=x)lo=m;else hi=m}if(lo**BigInt(k)!==x)throw Error('norm root');return lo}
for(let x of data.rows){let r=x.alt,d=BigInt(x.d),g=ir(BigInt(r.norm),np),bb=g-d*d*a;if(b===null)b=bb;else if(b!==bb)throw Error('b');let [u,v]=r.site.map(BigInt),num=u*g*BigInt(8*n);if(num%v)throw Error('e ratio');let E=num/v,hh=E-d*d*h00+2n*d*b;if(h11===null)h11=hh;else if(h11!==hh)throw Error('h11')}
return {G:[[String(a),"0"],["0",String(b)]],H:[[String(h00),String(b)],[String(b),String(h11)]],...rootReport([[a,0n],[0n,b]],[[h00,b],[b,h11]])}}
