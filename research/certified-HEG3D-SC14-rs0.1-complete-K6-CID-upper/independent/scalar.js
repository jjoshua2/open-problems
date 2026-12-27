function scalars(){
function gcd(a,b){a=a<0n?-a:a;while(b){[a,b]=[b,a%b]}return a}
class Q{constructor(n,d=1){n=BigInt(n);d=BigInt(d);if(d<0n){n=-n;d=-d}let g=gcd(n,d);this.n=n/g;this.d=d/g}add(z){return new Q(this.n*z.d+z.n*this.d,this.d*z.d)}neg(){return new Q(-this.n,this.d)}sub(z){return this.add(z.neg())}mul(z){return new Q(this.n*z.n,this.d*z.d)}pow(k){let r=new Q(1);for(let i=0;i<k;i++)r=r.mul(this);return r}div(z){return new Q(this.n*z.d,this.d*z.n)}lt(z){return this.n*z.d<z.n*this.d}str(){return this.n+'/'+this.d}}
function atan(m,n){let s=new Q(0);for(let j=0;j<n;j++)s=s.add(new Q(j%2?-1:1,BigInt(2*j+1)*BigInt(m)**BigInt(2*j+1)));return s}
let pLo=atan(5,30).mul(new Q(16)).sub(atan(239,31).mul(new Q(4))),pHi=atan(5,31).mul(new Q(16)).sub(atan(239,30).mul(new Q(4))),S=10n**12n,kl=new Q(130773167904650n,S),ku=new Q(130773167904674n,S),vl=new Q(819303063920n,S),vu=new Q(819303063925n,S),ml=new Q(51120767329625n,S),mu=new Q(51120767311606n,S),xiHi=new Q(2837297480n,1000000000n),xiLo=new Q(2837297479n,1000000000n);
let kc=new Q(72000000,3136),vc=new Q(3000,56),sc=new Q(3*1000*343,56);
let checks=[kl.pow(3).lt(kc.mul(pLo.pow(4))),kc.mul(pHi.pow(4)).lt(ku.pow(3)),vl.pow(3).lt(vc.div(pHi.pow(4))),vc.div(pLo.pow(4)).lt(vu.pow(3)),sc.mul(xiHi.pow(3)).div(pLo).lt(ml.pow(3)),mu.pow(3).lt(sc.mul(xiLo.pow(3)).div(pHi))];
let D=1n;for(let i=1n;i<=24n;i++)D=D*i/gcd(D,i);if(D!==5354228880n||checks.some(x=>!x))throw Error('directed constants');return {checks,D:String(D),pi:[pLo.str(),pHi.str()],coeff:[kl.str(),ku.str(),vl.str(),vu.str(),ml.neg().str(),mu.neg().str()]}}
