const abs=x=>x<0n?-x:x;
const gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a=='string'&&a.includes('/'))[a,b]=a.split('/').map(BigInt);a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}if(!b)throw Error('zero denom');const g=gcd(a,b);this.a=a/g;this.b=b/g}add(q){q=new Q(q);return new Q(this.a*q.b+q.a*this.b,this.b*q.b)}sub(q){q=new Q(q);return this.add(new Q(-q.a,q.b))}mul(q){q=new Q(q);return new Q(this.a*q.a,this.b*q.b)}div(q){q=new Q(q);return new Q(this.a*q.b,this.b*q.a)}cmp(q){q=new Q(q);const x=this.a*q.b-q.a*this.b;return x<0n?-1:x>0n?1:0}neg(){return new Q(-this.a,this.b)}abs(){return new Q(abs(this.a),this.b)}str(){return this.a+'/'+this.b}fl(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
const q=x=>new Q(x),zero=q(0),one=q(1);
const sqrt=n=>{if(n<0n)throw Error('sqrt');if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x){if(!(x*x<=n&&(x+1n)*(x+1n)>n))throw Error('sqrt bracket');return x}x=y}};
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
const occupied=m=>Array.from({length:10},(_,a)=>a).filter(a=>m>>a&1);
const min=(x,y)=>x.cmp(y)<0?x:y;
const max=(x,y)=>x.cmp(y)>0?x:y;
const fact=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return q(x)},pow=(a,n)=>{let x=one;for(let i=0;i<n;i++)x=x.mul(a);return x},int=(n,e)=>fact(n).div(pow(e,n+1));
const sum=a=>a.reduce((s,x)=>s.add(x),zero);
function mulRad(a,b){let p=Array(a.p.length+b.p.length-1).fill(zero);for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++)p[i+j]=p[i+j].add(a.p[i].mul(b.p[j]));return{p,e:a.e.add(b.e)}}
function derRad(a){return {e:a.e,p:a.p.map((x,i)=>(i+1<a.p.length?a.p[i+1].mul(i+1):zero).sub(x.mul(a.e)))}}
function integrate(a,n){return sum(a.p.map((p,i)=>p.mul(int(n+i,a.e))))}
function innerGamma(a,b,l){let z=zero;for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){if(!a.p[i].a||!b.p[j].a)continue;let n=i+2+l,m=j+1-l;if(m<0)throw Error("order");let t=int(m,b.e);for(let k=0;k<=n;k++)t=t.sub(pow(a.e,k).div(fact(k)).mul(int(m+k,a.e.add(b.e))));z=z.add(a.p[i].mul(b.p[j]).mul(int(n,a.e)).mul(t))}return z}
function trialCIndependent(prior){let a=q("57/10"),b=q(2),c=q("17/10"),r=[{p:[one],e:a},{p:[one,a.add(b).div(3).neg()],e:b},{p:[zero,one],e:c}],p=r.map(a=>mulRad(a,a)),N=p.map(a=>integrate(a,2));if(integrate(mulRad(r[0],r[1]),2).a)throw Error("s ortho");
 let e=r.map((a,i)=>{let dr=derRad(a),d2=derRad(dr),l=i===2?1:0,kin=integrate(mulRad(a,d2),2).add(integrate(mulRad(a,dr),1).mul(2)).sub(integrate(p[i],0).mul(l*(l+1))).mul("-1/2");return kin.sub(integrate(p[i],1).mul(6)).div(N[i])});
 let C=(a,b,l=0)=>innerGamma(a,b,l).add(innerGamma(b,a,l)),J=(i,j)=>C(p[i],p[j]).div(N[i].mul(N[j])),K=(i,j,l,ang)=>{let a=mulRad(r[i],r[j]);return C(a,a,l).div(N[i].mul(N[j])).mul(ang)},F0=J(2,2),F2=C(p[2],p[2],2).div(N[2].mul(N[2])),J11=J(0,0),J22=J(1,1),J12=J(0,1),K12=K(0,1,0,1),J1p=J(0,2),J2p=J(1,2),K1p=K(0,2,1,"1/3"),K2p=K(1,2,1,"1/3");
 let direct=q(3).div(2).mul(q("7/25")).sub("1/2"),exchange=q(3).div(2).mul("2/25"),net=direct.sub(exchange);
 let E=e[0].add(e[1]).add(e[2]).mul(2).add(J11).add(J22).add(J12.add(J1p).add(J2p).mul(4)).sub(K12.add(K1p).add(K2p).mul(2)).add(F0).add(net.mul(F2));
 let r0={a,b,c,nf:N[0],ng:N[1],nh:N[2],e1:e[0],e2:e[1],ep:e[2],J11,J22,J12,K12,J1p,J2p,K1p,K2p,F0,F2,E},old=prior.trialC.best;for(let k in r0)if(r0[k].str()!==old[k])throw Error("trial "+k+" "+r0[k].str()+" "+old[k]);return {fields:Object.fromEntries(Object.entries(r0).map(([k,v])=>[k,v.str()])),angular:{direct:direct.str(),exchange:exchange.str(),net:net.str()},orthogonality:"exact radial f,g"}
}
function physicalIndependent(prior){let U=q(prior.C.U),L=q("-202301/5000"),oldL=q("-1012/25"),oldD=q(prior.C.best.d),d=one.sub(U.add("40733/1000").div("45/4")),mean=d.add(1),empty=U.add("404621/10000").div("45/2"),cs=one.sub(d).mul("3/4"),fD=one.sub(U.add("9879/200").div(20)),fMean=q(2).sub(U.add("56953/1000").div(20)),fEmpty=U.add("1139/20").div(40),s2=q("-200967/5000"),s3=q("-146041/5000");
 let v={U,L,oldL,lowerGain:L.sub(oldL),d,oldD,gain:d.sub(oldD),mean,empty,cs,fD,fMean,fEmpty,s2,S2deficit:U.sub(s2),s3,S3gap:s3.sub(U),S3weight:U.sub(L).div(s3.sub(L)),S3gain:s3.sub(prior.C.best.spin[0].minimum.E)};
 // Alternate Taylor degree100, integer outward sqrt at 10^20; proves slightly refined lower, compare floor12.
 let spatial=[];for(let [name,d0]of [["scaled",d],["priorMz1",oldD],["fixedRescue",fD]])for(let m of ["3/2","25/16","2/1","3/1","4/1"]){let x=q(m).mul(2),e=sum(Array.from({length:101},(_,k)=>pow(x,k).div(fact(k)))),s=one.sub(one.add(x).add(x.mul(x).div(2)).div(e)),S=10n**20n,lo=v=>q(sqrt(v.mul(S*S).fl())).div(S),hi=v=>q(sqrt(v.mul(S*S).fl())+1n).div(S),a=s.mul(lo(d0)).sub(hi(one.sub(s.mul(s)).mul(one.sub(d0)))),p=max(zero,a).mul(max(zero,a));spatial.push({name,ZR:m,s:s.str(),floor12:p.mul(10n**12n).fl().toString()})}
 return{fields:Object.fromEntries(Object.entries(v).map(([k,x])=>[k,x.str()])),spatial}
}
