const gcd=(a,b)=>{while(b){let t=a%b;a=b;b=t;}return a<0n?-a:a;};
function q(a,b=1){a=BigInt(a);b=BigInt(b);if(!b)throw Error('zero');if(b<0n){a=-a;b=-b;}let g=gcd(a,b);return[a/g,b/g];}
const P=s=>{let z=String(s);if(z.includes('/'))return q(...z.split('/'));let[a,b='']=z.split('.');return q(a+b,10n**BigInt(b.length));},A=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>q(a[0]*b[0],a[1]*b[1]),N=a=>q(-a[0],a[1]),S=(a,b)=>A(a,N(b)),D=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>q(a[0]**BigInt(n),a[1]**BigInt(n)),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],str=a=>a.join('/'),abs=a=>a[0]<0n?N(a):a,min=(a,b)=>cmp(a,b)<=0n?a:b,max=(a,b)=>cmp(a,b)>=0n?a:b,sum=a=>a.reduce(A,q(0));
function ck(c,m){if(!c)throw Error(m);}
const comb=(n,k)=>{let x=1n;for(let j=1;j<=k;j++)x=x*BigInt(n+1-j)/BigInt(j);return x;},fac=[1n];for(let j=1;j<=64;j++)fac.push(fac[j-1]*BigInt(j));
function atan(d,n){let t=sum(Array.from({length:n},(_,j)=>q(j%2?-1:1,BigInt(2*j+1)*BigInt(d)**BigInt(2*j+1))));let s=A(t,q(n%2?-1:1,BigInt(2*n+1)*BigInt(d)**BigInt(2*n+1)));return[min(t,s),max(t,s)];}
const a=atan(5,32),b=atan(239,16),pi=[S(M(q(16),a[0]),M(q(4),b[1])),S(M(q(16),a[1]),M(q(4),b[0]))];
function sqrtI(x){let scale=10n**35n,lo=0n,hi=scale;while(hi*hi*x[1]<=x[0]*scale*scale)hi*=2n;while(hi-lo>1n){let m=(lo+hi)/2n;if(m*m*x[1]<=x[0]*scale*scale)lo=m;else hi=m;}return[q(lo,scale),q(hi,scale)];}
const ci=[D(q(1),sqrtI(pi[1])[1]),D(q(1),sqrtI(pi[0])[0])];
function low(x,scale=10n**18n){let n=x[0]*scale/x[1];if(x[0]<0n&&x[0]*scale%x[1])n--;return q(n,scale);}
function verifyCylinder(data){
 const O=q(0),I=q(1),S18=10n**18n;
 const up=x=>N(low(N(x),S18));const down=x=>low(x,S18);
 const pop=x=>{let c=0;while(x){x&=x-1;c++}return c};
 function basis(n){return Array.from({length:1<<n},(_,x)=>x).filter(x=>pop(x)===n/2)}
 function ring(w,k){let e=[];for(let y=0;y<k;y++)for(let x=0;x<w;x++){e.push([y*w+x,y*w+(x+1)%w,1]);if(y+1<k)e.push([y*w+x,(y+1)*w+x,1]);}return e}
 function qcheck(n,b,vec,e,sign){let ix=new Map(b.map((x,i)=>[x,i])),numer=0n,norm=0n,best=null;ck(vec.length===b.length&&vec.every(x=>Number.isSafeInteger(x)&&x>0),"q");
 for(let i=0;i<b.length;i++){let x=b[i],u=BigInt(vec[i]),h=0n;for(let [j,k,w] of e){let opp=(x>>j^x>>k)&1;h+=BigInt(opp?-w:w)*u;if(opp){let z=ix.get(x^(1<<j)^(1<<k));ck(z!==undefined,"sector");ck((sign(j)^sign(k))===(w>0?1:0),"Marshall sign");h-=2n*BigInt(Math.abs(w))*BigInt(vec[z]);}}numer+=h*u;norm+=u*u;let v=q(h,u);best=best===null?v:min(best,v);}return {num:String(numer),norm:String(norm),rowMin:str(best),Rayleigh:q(numer,4n*norm)}}
 function tile(z){let {w,k}=z,n=w*k,b=basis(n),all=(1<<n)-1,table=new Map(z.weights),e=ring(w,k),perms=[];for(let tx=0;tx<w;tx++)for(let sx of [1,-1])for(let sy of [1,-1])perms.push(Array.from({length:n},(_,i)=>((sy===1?(i/w|0):k-1-(i/w|0))*w+(tx+sx*(i%w)+w)%w)));
 let used=new Set(),vec=b.map(x=>{let c=x;for(let p of perms){let s=0;for(let i=0;i<n;i++)if(x>>i&1)s|=1<<p[i];c=Math.min(c,s,s^all)}used.add(c);return table.get(c)});ck(used.size===table.size&&table.size===z.orbits&&b.length===z.dim,"orbits");let h=qcheck(n,b,vec,e,i=>((i%w)+(i/w|0))&1);
 // exact spin flip symmetry and fixed Mz imply all one-site means zero, including omitted seams
 let ix=new Map(b.map((x,i)=>[x,i]));ck(vec.every((v,i)=>v===vec[ix.get(b[i]^all)]),"spinflip");
 let M=2*w,global=ring(w,M),allEdge=new Set(global.map(([a,b])=>[Math.min(a,b),Math.max(a,b)].join(","))),inner=new Set();for(let y=0;y<M;y+=k)for(let [a,b] of e){let x=a+y*w,z=b+y*w,key=[Math.min(x,z),Math.max(x,z)].join(",");ck(allEdge.has(key)&&!inner.has(key),"tile edge");inner.add(key)}ck(allEdge.size===global.length&&M%k===0&&global.length-inner.size===w*(M/k-1),"seams");
 return {w,k,dim:b.length,orbits:used.size,internal:inner.size,omitted:global.length-inner.size,num:h.num,norm:h.norm,U:str(D(h.Rayleigh,q(n)))};}
 let tiles=[tile(data.tiles.a),tile(data.tiles.b)],classes=[];for(let z of data.local){let w=z.w,d=z.d,sc=z.p===undefined?1:100,p=z.p||0,e=[];for(let i=0;i<w;i++){e.push([i,(i+1)%w,sc-p],[i+w,(i+1)%w+w,sc-p]);if(d)e.push([i,i+w,-sc*d]);}let r=qcheck(2*w,basis(2*w),z.q,e,i=>(i%w)&1);classes.push({w,d,p,sc,rowMin:r.rowMin,L:str(D(P(r.rowMin),q(8*sc*w)))});}
 function cf(w,p){let t=classes.filter(x=>x.w===w&&x.p===p&&x.d>0);ck(t.length===2,"class");return D(A(M(q(2),P(t.find(x=>x.d===1).L)),M(q(2*w-2),P(t.find(x=>x.d===2).L))),q(2*w));}
 // exp(-x) upper via reciprocal of positive Taylor partial, then outward grid
 function expm(x){let term=I,s=I;for(let j=1;j<=96;j++){term=D(M(term,x),q(j));s=A(s,term);}return up(D(I,s));}
 function lnup(x){let y=up(D(S(x,I),A(x,I))),s=O,t=y,yy=up(pow(y,2));ck(cmp(yy,I)<0n,'log range');for(let j=0;j<150;j++){s=up(A(s,up(D(t,q(2*j+1)))));t=up(M(t,yy));}return up(M(q(2),A(s,D(t,M(q(301),S(I,yy))))));}
 const ln2=lnup(q(2));let rows=[];for(let ts of ["0","0.005","0.008","0.009","0.01","0.015","0.02","0.025","0.026","0.027","0.028","0.03","0.04"]){let T=P(ts),U=P(tiles[0].U),base=S(cf(4,0),M(T,ln2)),best=base,pbest=0,controls=[];for(let p of [1,2,3,4,5,8,10,15,20]){let v=P(p+"/100"),L=S(cf(4,p),D(v,q(2)));if(T[0]){let x=D(v,T),Z=sum([I,M(q(3),expm(x)),M(q(7),expm(M(q(2),x))),M(q(5),expm(M(q(3),x)))]);L=S(L,M(D(T,q(4)),lnup(Z)));}if(cmp(L,best)>0n){best=L;pbest=p}controls.push({p,L:str(down(L))});}rows.push({T:ts,baseline:str(down(base)),best:str(down(best)),pbest,baselineStrict:cmp(base,U)>0n,strict:cmp(best,U)>0n,gap:str(down(S(best,U))),controls})}
 return {tiles,classes,ground:[4,6].map((w,i)=>({w,L:str(cf(w,0)),U:tiles[i].U,gap:str(S(cf(w,0),P(tiles[i].U)))})),rows};
}
