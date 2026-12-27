const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);

function audit(author){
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

const terms=[[[oneS,oneS]],[[oneS,all[0]],[all[0],oneS]],[[oneS,all[2]],[all[2],oneS]]];
const gram=terms.map((x,i)=>terms.map((y,j)=>x.reduce((s,A)=>s.add(y.reduce((t,B)=>t.add(overlap(A[0],B[0]).mul(overlap(A[1],B[1]))),zero)),zero)));
if(gram.some((r,i)=>r.some((v,j)=>i===j?v.cmp(0)<=0:v.a!==0n)))throw Error("gram");let ss=gram.map((r,i)=>r[i]);
function raw(m){return terms.map(x=>terms.map(y=>x.reduce((s,A)=>s.add(y.reduce((t,B)=>t.add(moment(pprod(A[0],B[0]),pprod(A[1],B[1]),0,m)),zero)),zero)))}
let J1=raw(1),J2=raw(2),str=M=>M.map(r=>r.map(v=>v.str())),equal=(A,B)=>JSON.stringify(str(A))===JSON.stringify(B);
if(!equal(J1,author.raw1)||!equal(J2,author.raw2))throw Error("raw moments");
const minor=(M,i,j)=>M.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j)),det=M=>M.length===0?one:M[0].reduce((z,v,j)=>z.add(v.mul(det(minor(M,0,j))).mul(j&1?-1:1)),zero),transpose=M=>M[0].map((_,i)=>M.map(r=>r[i])),matmul=(A,B)=>A.map(row=>transpose(B).map(col=>row.reduce((s,v,i)=>s.add(v.mul(col[i])),zero))),inverse=M=>{let d=det(M);if(!d.a)throw Error("singular");return transpose(M.map((r,i)=>r.map((_,j)=>det(minor(M,i,j)).mul((i+j)&1?-1:1).div(d))))},pd=M=>{if(M.some((r,i)=>r.some((v,j)=>v.cmp(M[j][i])!==0)))throw Error("nonsym");let p=M.map((_,i)=>det(M.slice(0,i+1).map(r=>r.slice(0,i+1))));return{pass:p.every(v=>v.cmp(0)>0),p:p.map(v=>v.str())}},cut=(M,g)=>g?M:M.slice(1).map(r=>r.slice(1)),submat=(A,B)=>A.map((r,i)=>r.map((v,j)=>v.sub(B[i][j]))),zeroMat=(A)=>A.every(r=>r.every(v=>!v.a));
if(!pd(J1).pass||!pd(J2).pass)throw Error("moments PD");
const result=[],T=10n**12n,tail=new Q(-17,8),b=[new Q(-5,2),new Q(-20,9)];
for(let row of author.results){let mode=row.mode,g=mode.endsWith("ground"),B=mode.startsWith("direct")?J1:mode.startsWith("tangent")?J2.map((r,i)=>r.map((v,j)=>v.add(i===j?ss[i].mul(9):zero).div(6))):null,controls=null;
if(!B){let G=g?ss:ss.slice(1),M=cut(J2,g),A=M.map((r,i)=>r.map(v=>v.div(G[i]))),N=A.length,trace=A.reduce((z,r,i)=>z.add(r[i]),zero);if(trace.cmp(100)>=0||!pd(M).pass)throw Error("sqrt init");let X=A.map((r,i)=>r.map((_,j)=>q(i===j?10:0)));for(let k=0;k<5;k++){let Y=matmul(A,inverse(X));X=X.map((r,i)=>r.map((v,j)=>v.add(Y[i][j]).div(2)));if(!zeroMat(submat(matmul(X,A),matmul(A,X))))throw Error("commutation")}let BB=X.map((r,i)=>r.map(v=>v.mul(G[i])));if(!pd(BB).pass||!pd(submat(BB,cut(J1,g))).pass)throw Error("direct sqrt upper PD");
controls={trace:trace.str(),metricRootPositive:pd(BB).pass,alternateDirectJ1Domination:pd(submat(BB,cut(J1,g))).p};B=g?BB:[[one,zero,zero],[zero,...BB[0]],[zero,...BB[1]]]}
if(!equal(B,row.J))throw Error("J matrix");
let realB=cut(B,g);if(!pd(realB).pass)throw Error("B PD");if(mode.startsWith("tangent")&&!pd(submat(realB,cut(J1,g))).pass)throw Error("tangent domination");
let K=B.slice(1).map((r,i)=>r.slice(1).map((v,j)=>g?v.sub(B[i+1][0].mul(B[0][j+1]).div(B[0][0])):v));if(!equal(K,row.K)||!pd(K).pass)throw Error("Schur");
if(g){let inv=inverse(B),kinv=inverse(K);if(!zeroMat(submat(inv.slice(1).map(r=>r.slice(1)),kinv)))throw Error("inverse identity")}
function test(t){if(t.cmp(tail)>0)return{pass:false,tail:true};let d=b.map(v=>t.sub(v));if(d.some(x=>x.cmp(0)<=0))throw Error("threshold");let A=K.map((r,i)=>r.map((v,j)=>(i===j?ss[i+1].div(d[i]):zero).sub(v)));return pd(A)}
let z=test(new Q(row.floor,T)),next=test(new Q(BigInt(row.floor)+1n,T)),target=test(new Q(-2173857743160n,T));if(!z.pass||next.pass||target.pass!==row.target||ss.some((x,i)=>x.str()!==row.ss[i]))throw Error("bound gate");
result.push({mode,ss:ss.map(v=>v.str()),J:str(B),K:str(K),floor:row.floor,pivots:z.p,next,target,controls})}
return{raw1:str(J1),raw2:str(J2),gram:str(gram),results:result}
}
module.exports=audit;