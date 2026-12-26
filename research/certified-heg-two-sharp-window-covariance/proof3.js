function verifyCross3(s,frozen){
let shapes={extended:build(old,half),base:build(old,[])},out=[],keys=[...new Set(s.cases.filter(x=>x.dim===3).map(x=>x.shape+" "+x.scale))];
function pshift(h,a,side,n){let c=side<0?a:N(a),v=side<0?N(h):h;return Array.from({length:n+1},(_,j)=>M(q(comb(n,j)),M(pow(c,n-j),pow(v,j))))}
function I(R,t){return A(S(M(q(1,2),M(pow(R,3),pow(t,2))),M(q(1,4),M(pow(R,2),pow(t,3)))),D(pow(t,5),q(80)))}
function cert(p,l,r){let stack=[[l,r,0]],cells=0,depth=0;while(stack.length){let[a,b,d]=stack.pop();cells++;depth=Math.max(depth,d);if(bern(p,a,b).every(x=>x[0]>=0n))continue;if(d>=20||hor(p,M(q(1,2),A(a,b)))[0]<0n)return{ok:false,cells,depth};let m=M(q(1,2),A(a,b));stack.push([a,m,d+1],[m,b,d+1])}return{ok:true,cells,depth}}
for(let key of keys){let[shape,scale]=key.split(" "),z=shapes[shape],rho=P(scale),h=D(rho,q(8)),C=A(D(z.g0,rho),M(q(3,4),M(pow(rho,2),z.m2))),contact=M(h,z.contacts[0]);for(let rs of s.R)for(let aa of s.aOverR){let R=P(rs),a=M(R,P(aa)),l=S(a,M(q(2),R)),r=A(a,M(q(2),R));if(cmp(r,contact)>=0n){out.push({shape,scale,R:rs,aOverR:aa,reason:"first exact contact in or before shifted lens support"});continue}let entry=frozen.find(v=>v.shape===shape&&v.scale===scale&&v.R===rs&&v.aOverR===aa);if(!entry?.lam)throw Error('frozen lambda');let lo=D(l,h),mid=D(a,h),hi=D(r,h),Imax=I(R,M(q(2),R)),runs=[];
for(let j=0;j<1;j++){let lam=P(entry.lam),rec=[],ok=true;for(let side of [-1,1]){let start=side<0?lo:mid,end=side<0?mid:hi,ps=[2,3,5].map(n=>pshift(h,a,side,n)),num=Array.from({length:7},(_,i)=>A(S(M(q(1,2),M(pow(R,3),ps[0][i]||q(0))),M(q(1,4),M(pow(R,2),ps[1][i]||q(0)))),D(ps[2][i]||q(0),q(80))));num[0]=S(num[0],Imax);
for(let n=0;n<z.pieces.length&&cmp(q(n),end)<0n;n++){let L=max(start,q(n)),U=min(end,q(n+1));if(cmp(L,U)>=0n)continue;let poly=z.pieces[n].map((v,i)=>A(M(M(q(4),M(a,lam)),v),num[i])),v=cert(poly,L,U);rec.push(v);if(!v.ok){ok=false;break}}if(!ok)break}
if(ok){runs={lam,rec,tries:entry.tries};break}}
if(!runs.lam)throw Error("cert fail "+key+rs+aa);out.push({shape,scale,R:rs,aOverR:aa,C:str(C),lam:str(runs.lam),cert:runs.rec,tries:runs.tries});
}}
return out;}