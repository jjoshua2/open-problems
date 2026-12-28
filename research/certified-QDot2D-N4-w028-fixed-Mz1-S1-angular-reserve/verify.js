function moments(){
const add=(a,b,sg=1n)=>{let z=new Map(a);for(let[k,v]of b)z.set(k,(z.get(k)||0n)+sg*v);for(let[k,v]of z)if(!v)z.delete(k);return z;},mul=(a,b)=>{let z=new Map;for(let[i,x]of a)for(let[j,y]of b)z.set(i+j,(z.get(i+j)||0n)+x*y);for(let[k,v]of z)if(!v)z.delete(k);return z;},scale=(a,b)=>new Map([...a].map(([k,v])=>[k,v*b])),one=new Map([[0,1n]]),varP=i=>new Map([[32**i,1n]]),sq=a=>mul(a,a),signs=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],coord=(r,c)=>signs[r].reduce((s,x,i)=>add(s,varP(2*i+c),BigInt(x)),new Map);
let X=signs.map((a,i)=>coord(i,0)),Y=signs.map((a,i)=>coord(i,1));function det(M){let z=new Map;function rec(i,used,P,s){if(i===4){z=add(z,P,BigInt(s));return;}for(let j=0;j<4;j++)if(!(used>>j&1)){let n=0;for(let k=j+1;k<4;k++)if(used>>k&1)n++;rec(i+1,used|1<<j,mul(P,M[i][j]),n%2?-s:s);}}rec(0,0,one,1);return z;}
const P=[0,1,2].map(t=>det(X.map((x,i)=>[one,x,Y[i],t===0?add(sq(x),sq(Y[i])):t===1?add(sq(x),sq(Y[i]),-1n):scale(mul(x,Y[i]),2n)])));
let d=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){let x=add(X[i],X[j],-1n),y=add(Y[i],Y[j],-1n);let a=add(sq(x),sq(y));if([...a.values()].some(v=>v%4n))throw Error('scale');d.push(new Map([...a].map(([k,v])=>[k,v/4n])));}
function G(a){let z=0n;for(let[k,c]of a){let n=k,m=c;for(let i=0;i<6;i++){let e=n%32;n=Math.floor(n/32);if(e%2){m=0n;break;}for(let j=e-1;j>0;j-=2)m*=BigInt(j);}z+=m;}return z;}
const sums=[2,3,4].map(k=>d.reduce((s,x)=>{let w=one;for(let i=0;i<k;i++)w=mul(w,x);return add(s,w);},new Map));const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
let Q=Array.from({length:6},(_,i)=>varP(i)).reduce((a,x)=>add(a,sq(x)),new Map),Gnum=add(add(scale(mul(Q,sums[0]),201n),scale(sums[1],-36n)),scale(mul(mul(Q,Q),Q),-499n)),G2=sq(Gnum);let rows=P.map((p,i)=>{let p2=sq(p),norm=G(p2),mom=sums.map((s,j)=>{let k=j+2,a=G(mul(p2,s)),b=norm*2n**BigInt(k);for(let t=0;t<k;t++)b*=BigInt(14+2*t);let g=gcd(a,b);return [String(a/g),String(b/g)];});let a=G(mul(p2,G2)),b=norm*144n**2n;for(let t=0;t<6;t++)b*=BigInt(14+2*t);let z=gcd(a,b);return {i,monom:p.size,norm:String(norm),mom,g2:[String(a/z),String(b/z)]};});
return {rows,cross:P.map(a=>P.map(b=>String(G(mul(a,b)))))};
}
function cert(m){
const F=10n**24n,T=10n**15n,R=(a,b=1n)=>{let c=a<0n?-a:a,d=b;while(d)[c,d]=[d,c%d];return[a/c,b/c]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let z=(l+h)/2n;if(z*z<=n)l=z;else h=z;}return l;},up=n=>root(n)+(root(n)**2n===n?0n:1n),str=a=>a.join('/');
let g=m.rows.map(r=>{let a=r.mom[0].map(BigInt),b=r.mom[1].map(BigInt);return add(mul(R(9n,4n),sub(a,R(3n,4n))),mul(R(2n),sub(sub(mul(R(5n,3n),a),b),R(8n,9n))));});
let g0=g.reduce((a,b)=>cmp(a,b)<0?a:b),s=R(11n,8n),M=add(mul(R(9n,4n),sub(s,R(3n,4n))),mul(R(2n),sub(sub(mul(R(5n,3n),s),mul(R(1n,2n),mul(s,s))),R(8n,9n))));
let om=up(cd(7n*F*F,25n)),base=12128417030075535n;
function lambda(x){let rho=up(cd(2n*x*F*F,T)),sum=add(g0,M),den=mul(R(rho,F),add(R(13n*om,F),mul(sum,R(rho,F))));return R(13n*g0[0]*den[1],g0[1]*den[0]);}
function ok(x){let t=lambda(x);return (x-base)*t[1]<=T*t[0];}
let l=base,h=base+T;if(ok(h))throw Error('bracket');while(h-l>1n){let x=(h+l)/2n;if(ok(x))l=x;else h=x;}
let floor=7n*(T+l)/25n,old=3675956768421149n,U=3719662244152792n;
return {g:g.map(str),g0:str(g0),M:str(M),sqrtOmegaUpper:String(om),radial:String(l),lambdaAtFloor:str(lambda(l)),lambdaAtNext:str(lambda(l+1n)),okFloor:ok(l),okNext:ok(l+1n),floor:String(floor),gain:String(floor-old),primary:floor>U,miss:String(U-floor),secondary:floor-old>=T/50n};
}
function strong(m){
const F=10n**24n,T=10n**15n,R=(a,b=1n)=>{let c=a<0n?-a:a,d=b;while(d)[c,d]=[d,c%d];return[a/c,b/c]},add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),sub=(a,b)=>add(a,[-b[0],b[1]]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],fd=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),cd=(a,b)=>-fd(-a,b),root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let z=(l+h)/2n;if(z*z<=n)l=z;else h=z;}return l;},up=n=>root(n)+(root(n)**2n===n?0n:1n),str=a=>a.join('/');
let g=m.rows.map(r=>{let a=r.mom[0].map(BigInt),b=r.mom[1].map(BigInt);return add(mul(R(9n,4n),sub(a,R(3n,4n))),mul(R(2n),sub(sub(mul(R(5n,3n),a),b),R(8n,9n))));});
let g0=g.reduce((a,b)=>cmp(a,b)<0?a:b),s=R(11n,8n),M=add(mul(R(9n,4n),sub(s,R(3n,4n))),mul(R(2n),sub(sub(mul(R(5n,3n),s),mul(R(1n,2n),mul(s,s))),R(8n,9n))));
let om=up(cd(7n*F*F,25n)),base=12128417030075535n;let cases=[];
function certify(mu,B,gap,label){function lam(x){let rho=up(cd(2n*x*F*F,T)),den=mul(R(rho,F),add(R(gap*om,F),mul(B,R(rho,F))));return R(gap*mu[0]*den[1],mu[1]*den[0]);}
function ok(x){let t=lam(x);return (x-base)*t[1]<=T*t[0];}
let l=base,h=base+T;if(ok(h))throw Error('bracket');while(h-l>1n){let x=(h+l)/2n;if(ok(x))l=x;else h=x;}
let floor=7n*(T+l)/25n,old=3675956768421149n,U=3719662244152792n;
return {label,mu:str(mu),B:str(B),gap:String(gap),radial:String(l),lambdaAtFloor:str(lam(l)),lambdaAtNext:str(lam(l+1n)),okFloor:ok(l),okNext:ok(l+1n),floor:String(floor),gain:String(floor-old),primary:floor>U,margin:String(floor-U),secondary:floor-old>=T/50n};}
cases.push(certify(g0,add(g0,M),28n,"parity-only"));
for(let i of [0,1]){let a=m.rows[i].g2.map(BigInt),mu=g[i],B=R(a[0]*mu[1],a[1]*mu[0]);if(cmp(a,mul(mu,mu))<0)throw Error('variance');cases.push(certify(mu,B,28n,i===0?"L0 exact-moment":"L±2 exact-moment"));}
return {g:g.map(str),g0:str(g0),M:str(M),sqrtOmegaUpper:String(om),cases};
}
const m=moments();console.log(JSON.stringify({moments:m,initial:cert(m),strong:strong(m)},null,2));