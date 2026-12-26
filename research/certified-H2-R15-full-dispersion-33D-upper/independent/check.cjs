function integrator(){
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a),R=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("zero d");let g=gcd(a,b);if(b<0n)g=-g;return [a/g,b/g]},z=R(0),one=R(1),plus=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>plus(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]),sc=(a,n,d=1n)=>mul(a,R(n,d)),fmt=a=>a.join("/"),parse=s=>R(...s.split("/")),cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];let fac=[1n];for(let i=1;i<=200;i++)fac.push(fac.at(-1)*BigInt(i));const F=n=>fac[n],C=(n,k)=>F(n)/(F(k)*F(n-k)),pow=(a,n)=>n>=0?R(a[0]**BigInt(n),a[1]**BigInt(n)):R(a[1]**BigInt(-n),a[0]**BigInt(-n));
const key=a=>a.join(","),unkey=s=>s.split(",").map(Number),sum=(a,b)=>a.map((x,i)=>x+b[i]);
function acc(m,k,v){if(v[0]===0n)return;let a=plus(m.get(k)||z,v);if(a[0])m.set(k,a);else m.delete(k)}
let M0=new Map(),K0=new Map(),charge0=new Map(),kernel0=new Map(),W0=new Map();
function moment(a){let k=key(a);if(M0.has(k))return M0.get(k);let [x,y,z0,r]=a;if((x|y|z0)&1)return z;let half=(x+y+z0)/2,angular=R(F(x)*F(y)*F(z0)*F(half),F(x/2)*F(y/2)*F(z0/2)*F(2*half+1)),n=x+y+z0+r;if(n+2<0)throw Error("radial");let out=mul(angular,R(F(n+2),2n**BigInt(n+1)));M0.set(k,out);return out;}
function gradPair(a,b){let k=key([...a,...b]);if(K0.has(k))return K0.get(k);let s=sum(a,b),v=z;for(let i=0;i<3;i++)if(a[i]&&b[i]){let t=[...s];t[i]-=2;v=plus(v,sc(moment(t),a[i]*b[i]))}let c=a[3]*(b[0]+b[1]+b[2])+b[3]*(a[0]+a[1]+a[2])+a[3]*b[3];if(c){let t=[...s];t[3]-=2;v=plus(v,sc(moment(t),c))}K0.set(k,v);return v;}
// Direct multivariate multinomial expansion of (1+t/2) K² (1+K[t+t²/4-w·u/2-u²/4])^-2,
// avoid author derivative recurrence.
function charge(a){let id=key(a);if(charge0.has(id))return charge0.get(id);let [x,y,z0,r]=a,p=new Map;for(let qx=0;qx<=x/2;qx++)for(let qy=0;qy<=y/2;qy++)for(let qz=0;qz<=z0/2;qz++){let lx=x-2*qx,ly=y-2*qy,lz=z0-2*qz,lc=lx+ly+lz,qc=qx+qy+qz;for(let num=0;num<=1&&num<=r;num++)for(let tq=0;tq<=(r-num)/2;tq++){let tl=r-num-2*tq,n=lc+qc+tl+tq;let sign=(n+r+lc+qc)%2?-1n:1n;
let a0=F(x)*F(y)*F(z0)*F(r)*F(n)*BigInt(n+1)*sign,b0=F(lx)*F(ly)*F(lz)*F(qx)*F(qy)*F(qz)*F(tl)*F(tq)*2n**BigInt(lc+2*qc+2*tq+num);
acc(p,key([lx,ly,lz,n+2]),neg(R(a0,b0)));
}}acc(p,key([0,0,0,0]),moment(a));let atzero=z;for(let[k,v]of p)if(unkey(k).slice(0,3).every(x=>x===0))atzero=plus(atzero,v);if(atzero[0]!==0n)throw Error("charge neutrality "+id);charge0.set(id,p);return p;}
function deriv(p,rate,radial){let q=new Map;for(let [k,v]of p){let n=Number(k);acc(q,String(n-(radial?2:1)),sc(v,n));if(rate)acc(q,String(n-(radial?1:0)),sc(v,-rate))}return q}
function kernel(x,y,zz,n){
let k=key([x,y,zz,n]);if(kernel0.has(k))return kernel0.get(k);if(x%2||y%2)return [z,z];let a=x/2,b=y/2,m=a+b,factor=R(F(x)*F(y),F(a)*F(b)*2n**BigInt(m));
let bare=new Map([["-1",one]]),exp=new Map;
// Explicit residue sum for 4^n/(k²(k²+4)^n), no recurrence.
for(let i=0;i<n;i++)for(let j=0;j<n-i;j++){let c=n-1-i-j;acc(exp,String(i-1),R(-C(n+c-1,c),F(i)*2n**BigInt(j)*4n**BigInt(c)))}
for(let i=0;i<m;i++){bare=deriv(bare,0,true);exp=deriv(exp,2,true)}
for(let i=0;i<zz;i++){bare=deriv(bare,0,false);exp=deriv(exp,2,false)}
const ev=p=>{let t=z;for(let [k,v]of p)t=plus(t,mul(v,pow(R(15),Number(k))));return mul(t,factor)};
let out=[ev(bare),ev(exp)];kernel0.set(k,out);return out;}
function W(a,b){let id=key([...a,...b]);if(W0.has(id))return W0.get(id);let combined=new Map;for(let [k,v]of charge(a))for(let [l,w]of charge(b)){let x=unkey(k),y=unkey(l),s=sum(x,y);if(s[0]%2||s[1]%2)continue;acc(combined,key(s),(x[0]+x[1]+x[2])%2?neg(mul(v,w)):mul(v,w))};let o=[z,z];for(let[k,v]of combined){let s=kernel(...unkey(k));o[0]=plus(o[0],mul(v,s[0]));o[1]=plus(o[1],mul(v,s[1]))}W0.set(id,o);return o;}
function matrix(a,b){let norm=z,bare=z,exp=z; // group potential product coefficients, directly compute gradient cross terms
let pp=new Map;for(let [k,c]of a)for(let[l,e]of b){let x=unkey(k),y=unkey(l),s=sum(x,y),v=mul(c,e),a0=x.slice(0,4),a1=x.slice(4),b0=y.slice(0,4),b1=y.slice(4),m0=moment(s.slice(0,4)),m1=moment(s.slice(4));acc(pp,key(s),v);bare=plus(bare,sc(mul(v,plus(mul(gradPair(a0,b0),m1),mul(m0,gradPair(a1,b1)))),1,2));}
for(let [k,v]of pp){let s=unkey(k),a=s.slice(0,4),b=s.slice(4),w=W(a,b);norm=plus(norm,mul(v,mul(moment(a),moment(b))));bare=plus(bare,mul(v,w[0]));exp=plus(exp,mul(v,w[1]));}return {norm,bare,exp};}
const poly=a=>new Map(a.map(([k,v])=>[k,parse(v)]));
function combine(arr,coef){let p=new Map;for(let i=0;i<arr.length;i++)for(let [k,v]of arr[i])acc(p,k,mul(v,coef[i]));return p}
let eSum=one,term=one;for(let i=1;i<=160;i++){term=sc(term,30,i);eSum=plus(eSum,term)} // e^30 positive; next-to-last ratio <1/4 yields remainder < term
const elo=div(one,plus(eSum,term)),ehi=div(one,eSum),ceil=(x,D)=>{let n=x[0]*D,d=x[1];return n>=0n?(n+d-1n)/d:n/d};
function end(m){let shifted=div(plus(m.bare,mul(m.exp,m.exp[0]<0n?elo:ehi)),m.norm),total=sub(shifted,one);return {shifted:fmt(shifted),total:fmt(total),upperFHa:String(ceil(total,10n**15n))}}
return {R,plus,sub,mul,div,sc,fmt,parse,cmp,poly,combine,matrix,end,moment,charge,kernel,gradPair};
}
function verify(data){
let I=integrator(),b=data.basis33,row=data.row33,B=b.b.map(I.poly),C=row.coefficients.map(x=>I.R(x,10n**15n)),M=[],count=0;
function eq(m,e){for(let k in m)if(I.fmt(m[k])!==e[k])throw Error("matrix mismatch "+k)}
for(let i=0;i<B.length;i++){let r=[];for(let j=0;j<=i;j++){let m=I.matrix(B[i],B[j]);eq(m,b.matrices[i][j]);r.push(Object.fromEntries(Object.entries(m).map(([k,x])=>[k,I.fmt(x)])));count++}M.push(r)}
let P=I.combine(B,C),p0=I.poly(row.witness);if(P.size!==479||p0.size!==P.size||[...P].some(([k,x])=>I.cmp(x,p0.get(k))!==0n))throw Error("polynomial mismatch");
let m=I.matrix(P,P);eq(m,row.exact);let endpoint=I.end(m);if(endpoint.upperFHa!=="-1000000625101506"||endpoint.shifted!==row.shiftedUpper)throw Error("endpoint");
let G=M.map((r,i)=>B.map((v,j)=>I.parse((i>=j?M[i][j]:M[j][i]).norm))),pivots=[];for(let k=0;k<G.length;k++){let p=G[k][k];if(p[0]<=0n)throw Error("rank");pivots.push(I.fmt(p));for(let i=k+1;i<G.length;i++)for(let j=k+1;j<G.length;j++)G[i][j]=I.sub(G[i][j],I.div(I.mul(G[i][k],G[k][j]),p))}
let b16=data.basis16,row16=data.row16,B16=b16.b.map(I.poly),p16=I.combine(B16,row16.coefficients.map(x=>I.R(x,10n**15n))),r16=I.poly(row16.witness);if(p16.size!==169||p16.size!==r16.size||[...p16].some(([k,x])=>I.cmp(x,r16.get(k))!==0n))throw Error("p16");let count16=0;for(let i=0;i<B16.length;i++)for(let j=0;j<=i;j++){eq(I.matrix(B16[i],B16[j]),b16.matrices[i][j]);count16++}let a16=I.matrix(p16,p16);eq(a16,row16.exact);
let split=data.split,sB=split.b.map(I.poly),countsplit=0;for(let i=0;i<sB.length;i++)for(let j=0;j<=i;j++){eq(I.matrix(sB[i],sB[j]),split.matrices[i][j]);countsplit++}let splitRows=[];for(let r of split.out){let coef=sB.map(()=>I.R(0));coef[0]=I.R(1);for(let i=0;i<r.ids.length;i++)coef[r.ids[i]]=I.R(r.coefs[i],10n**15n);let q=I.combine(sB,coef),a=I.matrix(q,q);eq(a,r.m);splitRows.push({terms:q.size,U:I.end(a).upperFHa})}
const R=I.R;function acc(P,k,v){let t=I.plus(P.get(k)||R(0),v);if(t[0])P.set(k,t);else P.delete(k)}
function compose(P,Q){let T=new Map;for(let [k,x]of P)for(let[l,y]of Q){let a=k.split(",").map(Number),b=l.split(",").map(Number);acc(T,a.map((v,i)=>v+b[i]).join(","),I.mul(x,y))}return T}
let zero=Array(8).fill(0),unit=new Map([[zero.join(","),R(1)]]),xyz=(off,i,r=0)=>{let a=zero.slice();a[off+i]++;a[off+3]=r;return a.join(",")};let p=(off,i)=>new Map([[xyz(off,i),R(1)],[xyz(off,i,1),R(1,4)]]),quad=(off,i)=>{let m=new Map,a=zero.slice();if(i<2){a[off+i]++;a[off+2]++;m.set(a.join(","),R(1))}else for(let j=0;j<3;j++){a=zero.slice();a[off+j]=2;m.set(a.join(","),j===2?R(1):R(-1,2))}return m};
let prior=new Map(unit);for(let i=0;i<3;i++){for(let [k,v]of compose(p(0,i),p(4,i)))acc(prior,k,I.sc(v,-41*(i===2?-2:1),100*15**3));for(let [k,v]of compose(p(0,i),quad(4,i)))acc(prior,k,I.sc(v,8*(i===2?-1:1),5*15**4));for(let [k,v]of compose(quad(0,i),p(4,i)))acc(prior,k,I.sc(v,-8*(i===2?-1:1),5*15**4))}
if(prior.size!==33)throw Error("prior terms");
let w=[0,1,2].map(i=>new Map([[xyz(4,i),R(1)],[xyz(0,i),R(-1)]])),W2=new Map;for(let x of w)for(let [k,v]of compose(x,x))acc(W2,k,v);let z2=compose(w[2],w[2]),P4=new Map;for(let[k,v]of compose(z2,z2))acc(P4,k,I.sc(v,35,8));for(let[k,v]of compose(z2,W2))acc(P4,k,I.sc(v,-30,8));for(let[k,v]of compose(W2,W2))acc(P4,k,I.sc(v,3,8));for(let[k]of P4){let a=k.split(",").map(Number);if(a.slice(0,4).every(x=>!x)||a.slice(4).every(x=>!x))P4.delete(k)}if(P4.size!==30)throw Error("p4");
let controls=[];for(let c of data.single){let t=new Map(prior);for(let[k,v]of P4)acc(t,k,I.sc(v,c.t,10n**12n));let a=I.matrix(t,t);eq(a,c);let ep=I.end(a);if(ep.upperFHa!==c.upperFHa)throw Error("prior upper");controls.push({t:c.t,terms:t.size,U:ep.upperFHa,exact:Object.fromEntries(Object.entries(a).map(([k,v])=>[k,I.fmt(v)]))})}
return {count,count16,countsplit,terms:P.size,pivots,exact:Object.fromEntries(Object.entries(m).map(([k,v])=>[k,I.fmt(v)])),endpoint,controls,splitRows,U16:I.end(a16).upperFHa,M};
}
if(typeof module!=="undefined"&&require.main===module){const fs=require("node:fs"),crypto=require("node:crypto"),path=require("node:path"),root=process.argv[2]||".";const refs={"basis33":"934ee42d8afc7d8b2e4527a3481c370a435f04f1","row33":"2e73c486d742029b6fb4fccef51f466836403f7e","basis16":"1dd77c112dcb9c3f8d210b59b739492b000017be","row16":"b194b361f555ecfb47bd6f0d1ea6c0d36e7d34af","split":"7dbabb3ed68692c210f3d8d3184eb8d88f489873","single":"54ad273a5a670e72574fb7bac8ffcce837d58302"};let data={};for(let [k,s]of Object.entries(refs)){let b=fs.readFileSync(path.join(root,k+".json"));if(crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex")!==s)throw Error(k);data[k]=JSON.parse(b)}console.log(JSON.stringify(verify(data),null,2));}
