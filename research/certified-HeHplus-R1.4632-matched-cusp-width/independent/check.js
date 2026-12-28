function peer(proposal){
const S=10n**65n,assert=(v,m)=>{if(!v)throw Error(m)},gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a},f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}assert(b>0n,'den');let g=gcd(a,b);return[a/g,b/g]},parse=x=>{let s=String(x),neg=s[0]==='-';if(neg)s=s.slice(1);let [a,b='']=s.split('.');return f(BigInt((neg?'-':'')+a+b),10n**BigInt(b.length))},ad=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),ne=a=>[-a[0],a[1]],su=(a,b)=>ad(a,ne(b)),mu=(a,b)=>f(a[0]*b[0],a[1]*b[1]),di=(a,b)=>f(a[0]*b[1],a[1]*b[0]),sc=(a,b,c=1n)=>mu(a,f(b,c)),sq=a=>mu(a,a),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1],zero=f(0),one=f(1),R=f(1829,1250),floor=(a,b)=>a/b-(a<0n&&a%b?1n:0n),ceil=(a,b)=>-floor(-a,b);
const iv=a=>[floor(a[0]*S,a[1]),ceil(a[0]*S,a[1])],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b)),min=a=>a.reduce((p,q)=>p<q?p:q),max=a=>a.reduce((p,q)=>p>q?p:q),mul=(a,b)=>{let x=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]];return[floor(min(x),S),ceil(max(x),S)]},div=(a,b)=>{assert(b[0]>0n,'iv div');return mul(a,[floor(S*S,b[1]),ceil(S*S,b[0])])},isc=(a,b,c=1n)=>mul(a,iv(f(b,c)));
function root(x){if(x<2n)return x;let q=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(q+x/q)/2n;if(z>=q)return q;q=z}}
function sqrt(a){assert(a[0]>=0n,'sqrt');let l=root(a[0]*S),h=root(a[1]*S);return[l,h+(h*h<a[1]*S?1n:0n)]}
function atan(n,count){let r=zero;for(let j=0;j<count;j++)r=ad(r,f(j%2?-1:1,BigInt(2*j+1)*BigInt(n)**BigInt(2*j+1)));return r}
let pi=[iv(su(sc(atan(5,90),16),sc(atan(239,91),4)))[0],iv(su(sc(atan(5,91),16),sc(atan(239,90),4)))[1]],oneI=[S,S],zeroI=[0n,0n],expCache=new Map,coulCache=new Map,expCount=0,maxT=0;
function expPos(a){assert(a[0]>=0n,'exp sign');let k=0;while(a[1]>S/2n){a=[floor(a[0],2n),ceil(a[1],2n)];k++}let term=oneI,sum=oneI;for(let j=1;j<=100;j++){term=isc(mul(term,a),1,j);sum=add(sum,term)}let r=isc(a,1,101),tail=div(mul(term,r),sub(oneI,r));sum=[sum[0],sum[1]+tail[1]];for(let j=0;j<k;j++)sum=mul(sum,sum);return sum}
function exp(x){let ky=x.join('/');if(expCache.has(ky))return expCache.get(ky);let y=x[0]<0n?div(oneI,expPos(iv(ne(x)))):expPos(iv(x));expCache.set(ky,y);expCount++;return y}
function coul(alpha,d2){let t=mu(alpha,d2),ky=alpha.join('/')+':'+t.join('/');if(coulCache.has(ky))return coulCache.get(ky);assert(t[0]>=0n&&alpha[0]>0n,'Boys domain');maxT=Math.max(maxT,Number(t[0])/Number(t[1]));let T=iv(t);if(cmp(t,f(64))>=0n){let all=isc(sqrt(div(pi,T)),1,2),tail=div(exp(ne(t)),isc(T,2)),boys=[all[0]-tail[1],all[1]],res=isc(mul(sqrt(div(iv(alpha),pi)),boys),2);coulCache.set(ky,res);return res}let term=oneI,sum=oneI;let j=0,r;for(j=1;j<=1800;j++){term=isc(mul(term,T),2,2*j+1);sum=add(sum,term);r=isc(T,2,2*j+3);if(r[1]<S/2n&&term[1]<100n)break}assert(j<=1800&&r[1]<S,'Boys tail');let tail=div(mul(term,r),sub(oneI,r));let boys=mul(exp(ne(t)),[sum[0],sum[1]+tail[1]]),res=isc(mul(sqrt(div(iv(alpha),pi)),boys),2);coulCache.set(ky,res);return res}
function pars(p){let[a,b,c,d,e]=p.map(parse),A=ad(ad(a,b),e),B=ad(ad(c,d),e),C=ne(e);assert(A[0]>0n&&su(mu(A,B),sq(C))[0]>0n,'PD primitive');return[A,B,C,mu(b,R),mu(d,R),mu(ad(b,d),sq(R))]}
let basis=proposal.basis.map(pars);assert(proposal.vecs.every(v=>v.q.length===basis.length&&v.q.every(Number.isSafeInteger)),'q');
function elem(p,q){
let [a,b,c,l,m,n]=p,[A,B,C,L,M,N]=q;
// Independent gradient-product kinetic, rational completed-square coordinates.
// For r with covariance D^-1/2, T=2 E[(p.r-l).(q.r-L)].
let F=ad(a,A),G=ad(b,B),J=ad(c,C),d=su(mu(F,G),sq(J)),v=ad(l,L),w=ad(m,M);
assert(d[0]>0n,'SPD sum');
let x=di(G,d),y=di(F,d),z=di(ne(J),d),u=di(su(mu(G,v),mu(J,w)),d),t=di(su(mu(F,w),mu(J,v)),d);
let ex=su(ad(mu(u,v),mu(t,w)),ad(n,N)),ov=div(exp(ex),mul(iv(d),sqrt(iv(d))));
let ux=su(ad(mu(a,u),mu(c,t)),l),uy=su(ad(mu(c,u),mu(b,t)),m),vx=su(ad(mu(A,u),mu(C,t)),L),vy=su(ad(mu(C,u),mu(B,t)),M);
let tr=ad(ad(mu(x,ad(mu(a,A),mu(c,C))),mu(y,ad(mu(b,B),mu(c,C)))),mu(z,ad(mu(c,ad(A,B)),mu(C,ad(a,b)))));
let kinetic=ad(sc(tr,3),sc(ad(mu(ux,vx),mu(uy,vy)),2));
// Projected pair variance D^-1_{11}+D^-1_{22}-2D^-1_{12} = (F+G+2J)/d.
let EE=iv(ad(kinetic,di(f(2),R)));
for(let [variance,center,Z,origin] of [[G,u,2,zero],[G,u,1,R],[F,t,2,zero],[F,t,1,R]])EE=sub(EE,isc(coul(di(d,variance),sq(su(center,origin))),Z));
EE=add(EE,coul(di(d,ad(ad(F,G),sc(J,2))),sq(su(u,t))));
return[ov,mul(ov,EE)]
}

const dim=proposal.vecs.length,make=()=>Array.from({length:dim},()=>Array.from({length:dim},()=>zeroI)),G=make(),H=make();
for(let i=0;i<basis.length;i++)for(let j=0;j<=i;j++){let [s0,h0]=elem(basis[i],basis[j]),v=basis[j],sw=[v[1],v[0],v[2],v[4],v[3],v[5]],[s1,h1]=elem(basis[i],sw),s=add(s0,isc(s1,proposal.sgn)),h=add(h0,isc(h1,proposal.sgn));for(let k=0;k<dim;k++)for(let l=0;l<=k;l++){let q=BigInt(proposal.vecs[k].q[i])*BigInt(proposal.vecs[l].q[j]);if(i!==j)q+=BigInt(proposal.vecs[k].q[j])*BigInt(proposal.vecs[l].q[i]);G[k][l]=add(G[k][l],isc(s,q));H[k][l]=add(H[k][l],isc(h,q));}}
for(let i=0;i<dim;i++)for(let j=0;j<i;j++){G[j][i]=G[i][j];H[j][i]=H[i][j]}
function check(A){let M=A.map(r=>r.map(v=>v.slice())),piv=[];for(let i=0;i<M.length;i++){let p=M[i][i];piv.push(p.map(String));if(p[0]<=0n)return {pass:false,negative:p[1]<0n,piv};for(let j=i+1;j<M.length;j++)for(let k=i+1;k<=j;k++){M[j][k]=sub(M[j][k],div(mul(M[j][i],M[k][i]),p));M[k][j]=M[j][k]}}return{pass:true,piv}}

const results=[];let scale=10n**12n;
function mat(ids,energy){return ids.map(i=>ids.map(j=>sub(isc(G[i][j],energy,scale),H[i][j])))}
for(let group of proposal.groups){let ids=group.ids,gg=ids.map(i=>ids.map(j=>G[i][j])),hh=ids.map(i=>ids.map(j=>H[i][j])),gram=check(gg);assert(gram.pass,"gram");let E=div(hh[0][0],gg[0][0]),first=[floor(E[0]*scale,S),ceil(E[1]*scale,S)].map(String),upper=first[1],lower=first[0],bounds=null;if(ids.length===2){let l=-4n*scale,u=0n;assert(check(mat(ids,l)).negative&&check(mat(ids,u)).pass,"initial gate");while(u-l>1n){let m=floor(l+u,2n),z=check(mat(ids,m));if(z.pass)u=m;else if(z.negative)l=m;else throw Error("ambiguous rank2 gate "+m)}lower=l.toString();upper=u.toString();bounds={lower:check(mat(ids,l)),upper:check(mat(ids,u))}}results.push({label:group.label,k:group.k,first,exc:[lower,upper],gram,bounds,G:gg.map(r=>r.map(v=>v.map(String))),H:hh.map(r=>r.map(v=>v.map(String)))})}
return{sgn:proposal.sgn,mode:proposal.mode,pairs:basis.length*(basis.length+1)/2,primitive:basis.length*(basis.length+1),results,expCount,coulCount:coulCache.size,maxT,pi:pi.map(String),precision:65}
}

return peer