
function heAudit(prior) {
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b){[a,b]=[b,a%b]}return a};
 class Q{constructor(a,b=1n){if(a instanceof Q){this.a=a.a;this.b=a.b;return}if(typeof a==="string"&&a.includes("/"))[a,b]=a.split("/").map(BigInt);a=BigInt(a);b=BigInt(b);if(b===0n)throw Error("zero");if(b<0n){a=-a;b=-b}let g=gcd(a,b);this.a=a/g;this.b=b/g}add(x){x=new Q(x);return new Q(this.a*x.b+x.a*this.b,this.b*x.b)}sub(x){x=new Q(x);return this.add(new Q(-x.a,x.b))}mul(x){x=new Q(x);return new Q(this.a*x.a,this.b*x.b)}div(x){x=new Q(x);return new Q(this.a*x.b,this.b*x.a)}cmp(x){x=new Q(x);let d=this.a*x.b-x.a*this.b;return d<0n?-1:d>0n?1:0}str(){return this.a+"/"+this.b}floor(){return this.a>=0n?this.a/this.b:(this.a-this.b+1n)/this.b}}
 const q=(a,b=1n)=>new Q(a,b),zero=q(0),one=q(1),fact=n=>{let t=1n;for(let i=2;i<=n;i++)t*=BigInt(i);return t},bin=(n,k)=>fact(n)/(fact(k)*fact(n-k)),pow=(x,n)=>{x=q(x);if(n<0)return pow(q(x.b,x.a),-n);return q(x.a**BigInt(n),x.b**BigInt(n))},I=(n,a)=>{if(n<0)throw Error('negative power');return q(fact(n)).div(pow(a,n+1))};
 const orbs=[{n:1,a:q(2),p:[one]},{n:2,a:one,p:[one,q(-1)]},{n:3,a:q(2,3),p:[q(3),q(-4),q(8,9)]}];
 // Literal ODE: -1/2(r²R''+2rR')−2rR=−2/n² r²R.
 for(let {n,a,p}of orbs){let z=Array(p.length+2).fill(zero);for(let i=0;i<p.length;i++){z[i]=z[i].sub(p[i].mul(q(i*(i+1),2)));z[i+1]=z[i+1].add(p[i].mul(a.mul(i+1).sub(2)));z[i+2]=z[i+2].add(p[i].mul(q(2,n*n).sub(a.mul(a).div(2))))}if(z.some(x=>x.a))throw Error('ODE')}
 function prod(o,p){let b=Array(o.p.length+p.p.length-1).fill(zero);for(let i=0;i<o.p.length;i++)for(let j=0;j<p.p.length;j++)b[i+j]=b[i+j].add(o.p[i].mul(p.p[j]));return{a:o.a.add(p.a),p:b}}
 const Gram=orbs.map(o=>orbs.map(p=>{let f=prod(o,p);return f.p.reduce((s,v,i)=>s.add(v.mul(I(i+2,f.a))),zero)}));
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){if(i!==j&&Gram[i][j].a)throw Error('orth');if(i===j&&Gram[i][j].cmp(0)<=0)throw Error('norm')}
 // Direct split r=s+u to independently integrate angular means r+s²/(3r) or r²+s².
 function tri(a,b,p,t){let z=zero;for(let k=0;k<=p;k++)z=z.add(q(bin(p,k)).mul(I(k,a)).mul(I(p-k+t,a.add(b))));return z}
 function mom(A,B,m){let kernel=m===1?[[1,0,one],[-1,2,q(1,3)]]:[[2,0,one],[0,2,one]],z=zero;
 for(let i=0;i<A.p.length;i++)for(let j=0;j<B.p.length;j++)for(let [u,v,w]of kernel){let c=A.p[i].mul(B.p[j]).mul(w);z=z.add(c.mul(tri(A.a,B.a,i+2+u,j+2+v).add(tri(B.a,A.a,j+2+u,i+2+v))))}return z}
 const f=orbs.slice(1),a=orbs[0],S=f.map(x=>Gram[0][0].mul(Gram[x.n-1][x.n-1]));
 const J=[1,2].map(m=>f.map(x=>f.map(y=>mom(prod(a,a),prod(x,y),m).sub(mom(prod(a,y),prod(x,a),m)))));
 for(let m=0;m<2;m++){let old=prior.rows.find(x=>x.n===3&&x.l===0&&x.sg===-1&&x.m===m+1);if(J[m].some((a,i)=>a.some((b,j)=>b.str()!==old.J[i][j]))||S.some((x,i)=>x.str()!==old.ss[i]))throw Error('prior exact')}
 const K1=J[0][1][1].sub(J[0][1][0].mul(J[0][0][1]).div(J[0][0][0]));for(let j of J){if(j[0][0].cmp(0)<=0||j[1][1].cmp(0)<=0||j[0][0].mul(j[1][1]).sub(j[0][1].mul(j[1][0])).cmp(0)<=0)throw Error('PD')}if(K1.cmp(0)<=0)throw Error('Schur');
 const T=10n**12n,bare=q(-20,9),tail=q(-17,8),U=q(-2173857743160n,T),other=q(-2173072949337n,T),rawAux=bare.add(S[1].div(K1)),rawNo=bare.add(S[1].div(J[0][1][1]));
 const gates=[q(-216,100),tail,U.add(q(1,10000))].map(t=>{let d=t.sub(bare),a=S[1].sub(d.mul(K1)),b=S[1].sub(d.mul(J[0][1][1])),c=S[1].sub(d.mul(d).mul(J[1][1][1]));if(d.cmp(0)<=0||t.cmp(tail)>0)throw Error('gate');
 return {t:t.str(),aux:a.str(),direct:b.str(),sq:c.str(),auxPass:a.cmp(0)>0,directPass:b.cmp(0)>0,sqPass:c.cmp(0)>0,barePass:bare.cmp(t)>=0};});
 const result={Gram:Gram.map(a=>a.map(x=>x.str())),S:S.map(x=>x.str()),J:J.map(a=>a.map(b=>b.map(x=>x.str()))),K1:K1.str(),rawAux:rawAux.str(),rawNo:rawNo.str(),gates,tail:tail.str(),bare:bare.str(),tripletU:U.str(),tripletRadialSep:tail.sub(U).str(),otherFloor:other.str(),globalNextSep:other.sub(U).str()};
 if(!gates[1].auxPass||!gates[1].directPass||tail.cmp(other)<=0)throw Error('expected verified');
 return result;
}

if(typeof require!=="undefined"&&require.main===module)console.log(JSON.stringify(heAudit(JSON.parse(require("fs").readFileSync(process.argv[2],"utf8")))));
