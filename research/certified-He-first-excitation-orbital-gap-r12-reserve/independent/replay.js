const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);

function audit(rows){
const F=n=>{let z=1n;for(let k=1;k<=n;k++)z*=BigInt(k);return z},bin=(n,k)=>F(n)/(F(k)*F(n-k)),pow=(x,n)=>{x=q(x);return n<0?pow(new Q(x.b,x.a),-n):new Q(x.a**BigInt(n),x.b**BigInt(n))},I=(n,e)=>{if(n<0)throw Error("radial power");return q(F(n)).div(pow(e,n+1))};
function R(n,l){let m=n-l-1,a=new Q(2,n),p=Array(l+m+1).fill(zero);for(let j=0;j<=m;j++)p[l+j]=new Q((j%2?-1n:1n)*bin(m+2*l+1,m-j),F(j)).mul(pow(new Q(4,n),j));if(n===2&&l===0)p=p.map(x=>x.div(2));return{n,l,a,p}}
const oneS=R(1,0),all=[R(2,0),R(2,1),R(3,0),R(3,1),R(3,2)];
// Verify one-electron hydrogenic radial ODE after clearing r²: -1/2(r²R''+2rR'-l(l+1)R)-2rR=−2/n²·r²R.
for(let r of [oneS,...all]){let o=Array(r.p.length+2).fill(zero),a=r.a,l=r.l;for(let i=0;i<r.p.length;i++){let z=r.p[i];o[i]=o[i].add(z.mul(new Q(l*(l+1)-i*(i+1),2)));o[i+1]=o[i+1].add(z.mul(a.mul(i+1).sub(2)));o[i+2]=o[i+2].add(z.mul(new Q(2,r.n*r.n).sub(a.mul(a).div(2))))}if(o.some(v=>v.a))throw Error("hydrogen equation")}
function pprod(a,b){let p=Array(a.p.length+b.p.length-1).fill(zero);for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)p[i+j]=p[i+j].add(a.p[i].mul(b.p[j]));return{a:a.a.add(b.a),p}}
function overlap(a,b){let t=pprod(a,b);return t.p.reduce((s,v,i)=>s.add(v.mul(I(i+2,t.a))),zero)}
for(let a of [oneS,...all])for(let b of [oneS,...all])if(a!==b&&a.l===b.l&&overlap(a,b).a)throw Error("radial orth");
function kernel(l,m){let P=l===0?[one]:l===1?[zero,one]:[new Q(-1,2),zero,new Q(3,2)],out=new Map;for(let j=0;j<P.length;j++)if(P[j].a)for(let a=0;a<=j;a++)for(let b=0;b<=j-a;b++){let c=j-a-b,coef=P[j].mul(new Q(F(j)*(c%2?-1n:1n),F(a)*F(b)*F(c)*2n**BigInt(j+1))),N=m+2+2*c;coef=coef.div(N);for(let k=1;k<=N;k+=2){let u=2*a-j-1+N-k,v=2*b-j-1+k,key=u+","+v,z=coef.mul(2n*bin(N,k));out.set(key,(out.get(key)||zero).add(z))}}return [...out].filter(([_,v])=>v.a).map(([k,v])=>[...k.split(",").map(Number),v])}
// Integrate r≥s by *lower* incomplete gamma in s, not r=s+u.
function order(a,b,p,t){if(p<0||t<0)throw Error("power");let z=zero;for(let k=0;k<=t;k++)z=z.add(pow(b,k).div(F(k)).mul(I(p+k,a.add(b))));return I(t,b).mul(I(p,a).sub(z))}
function moment(a,b,l,m){let z=zero;for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)if(a.p[i].a&&b.p[j].a)for(let [u,v,c]of kernel(l,m)){let d=a.p[i].mul(b.p[j]).mul(c);z=z.add(d.mul(order(a.a,b.a,i+2+u,j+2+v).add(order(b.a,a.a,j+2+u,i+2+v))))}return z}
let out=[];const T=10n**12n;for(let r of rows){let orb=all.filter(a=>a.n<=r.n&&a.l===r.l),ss=orb.map(a=>overlap(oneS,oneS).mul(overlap(a,a))),J=orb.map(a=>orb.map(b=>moment(pprod(oneS,oneS),pprod(a,b),0,r.m).add(moment(pprod(oneS,b),pprod(a,oneS),r.l,r.m).mul(r.sg))));if(ss.some((x,i)=>x.str()!==r.ss[i])||J.some((a,i)=>a.some((x,j)=>x.str()!==r.J[i][j])))throw Error("moment exact");
let tail=q(-2).sub(new Q(2,(r.n+1)**2)),bare=orb.map(a=>q(-2).sub(new Q(2,a.n*a.n)));function test(t){if(t.cmp(tail)>0)return{pass:false,tail:true};let D=bare.map(a=>t.sub(a));if(D.some(x=>x.cmp(0)<=0))throw Error("threshold");
let A=J.map((a,i)=>a.map((v,j)=>(i===j?ss[i].div(pow(D[i],r.m)):zero).sub(v))),p=[A[0][0]];if(A.length===2)p.push(A[0][0].mul(A[1][1]).sub(A[0][1].mul(A[1][0])));return{pass:p.every(x=>x.cmp(0)>0),p:p.map(x=>x.str())}}
let z=test(new Q(r.lo,T)),next=test(new Q(BigInt(r.lo)+1n,T));if(!z.pass||next.pass||tail.str()!==r.tail)throw Error("gate");out.push({n:r.n,l:r.l,sg:r.sg,m:r.m,ss:ss.map(x=>x.str()),J:J.map(a=>a.map(x=>x.str())),lo:r.lo,positive:z.p,next,tail:tail.str()})}
return{rows:out,kernels:[0,1,2].flatMap(l=>[1,2].map(m=>({l,m,powers:kernel(l,m).map(([a,b,c])=>[a,b,c.str()])})))}
}
module.exports=audit;