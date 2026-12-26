function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a}
class Q{
 constructor(n,d=1n){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}if(d===0n)throw Error('zero');const g=gcd(n,d);this.n=n/g;this.d=d/g}
 static f(x){if(x instanceof Q)return x;if(typeof x==="bigint")return new Q(x);x=String(x);if(x.includes("/")){const [a,b]=x.split("/");return new Q(a,b)}if(x.includes(".")){let sign=x.startsWith("-")?-1n:1n;x=x.replace("-","");const [a,b]=x.split(".");return new Q(sign*BigInt(a+b),10n**BigInt(b.length))}return new Q(x)}
 add(b){b=Q.f(b);return new Q(this.n*b.d+b.n*this.d,this.d*b.d)}
 sub(b){b=Q.f(b);return new Q(this.n*b.d-b.n*this.d,this.d*b.d)}
 mul(b){b=Q.f(b);return new Q(this.n*b.n,this.d*b.d)}
 div(b){b=Q.f(b);return new Q(this.n*b.d,this.d*b.n)}
 pow(k){return new Q(this.n**BigInt(k),this.d**BigInt(k))}
 cmp(b){b=Q.f(b);const d=this.n*b.d-b.n*this.d;return d<0n?-1:d>0n?1:0}
 str(){return this.d===1n?String(this.n):this.n+"/"+this.d}
}
const q=Q.f,G=10n**50n,D=10n**12n;
const ok=(x,msg)=>{if(!x)throw Error(msg||"assert")};
function fld(n,d){return n>=0n?n/d:-((-n+d-1n)/d)}
function floor(x,g=G){x=q(x);return new Q(fld(x.n*g,x.d),g)}
function ceil(x,g=G){x=q(x);return new Q(-fld(-x.n*g,x.d),g)}
function min(...x){return x.map(q).reduce((a,b)=>a.cmp(b)<0?a:b)}
function max(...x){return x.map(q).reduce((a,b)=>a.cmp(b)>0?a:b)}
function isqrt(n){ok(n>=0n);if(n<2n)return n;let r=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let s=(r+n/r)>>1n;if(s>=r)return r;r=s}}
function sqrtUp(x){const n=x.n*G*G/x.d,r=isqrt(n);const z=new Q(r,G);return z.pow(2).cmp(x)===0?z:new Q(r+1n,G)}

const U=q("-.426719952"),t=q("3/5"),L=q("-3.6555"),b=U.mul(4).sub(L).div(t.mul(8)),alpha=q(1).div(t.mul(2)),geom=q("4.1675").div(10).pow(2);
ok(b.pow(2).cmp(geom)<0);
const rows=[];
for(const T0 of [".001",".005",".01",".015",".02",".025",".03",".04",".05",".1"]){let T=q(T0),e=T.mul("7/10"),A=b.add(alpha.mul(e)),c=alpha.mul(geom).mul(e),x=A.mul(b).add(sqrtUp(A.mul(b).pow(2).add(A.mul(c).mul(4)))).div(2);rows.push([T.str(),ceil(min(geom,x),D).str(),x.cmp(geom)<0])}
ok(rows.filter(x=>x[2]).length===4);text({b:b.str(),ground:b.pow(2).str(),geom:geom.str(),rows})
