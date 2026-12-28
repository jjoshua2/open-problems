function piGuard(){
const D=10n**45n,ceil=(a,b)=>(a+b-1n)/b;let L=0n,U=0n;
for(let a of [2n,3n])for(let n=0n;n<=100n;n++){let den=(2n*n+1n)*a**(2n*n+1n);if(n%2n===0n){L+=D/den;U+=ceil(D,den);}else{L-=ceil(D,den);U-=D/den;}if(n===100n)L-=ceil(D,203n*a**203n);}
L*=4n;U*=4n;const claimed=3141592653589793238462643383280n*10n**15n;if(U>claimed)throw Error('pi');return [String(L),String(U)];}
function run(){
const D=10n**30n,p=959921364904n*10n**18n,e=D-p,ceil=(a,b)=>(a+b-1n)/b;
const root=n=>{let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){let m=(l+h)/2n;if(m*m<=n)l=m;else h=m;}return l;},up=n=>root(n)+(root(n)**2n===n?0n:1n);
const base=[];for(let s=0;s<2;s++)for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)base.push(s*10000+(x+20)*100+y+20);
const key=a=>a.join(','),q0=new Map([[key(base),1n]]);let actions=0;
function rho(v,dx,dy,sp){let out=new Map;for(const [k,z]of v){let a=k.split(',').map(Number);for(let i=0;i<a.length;i++){let s=Math.floor(a[i]/10000);if(s!==sp)continue;let b=a.slice();b.splice(i,1);let j0=a[i]+100*dx+dy,j=b.findIndex(x=>x>=j0);if(j<0)j=b.length;if(b[j]===j0)continue;b.splice(j,0,j0);let kk=key(b),sg=(i+j)%2?-1n:1n;out.set(kk,(out.get(kk)||0n)+sg*z);actions++;}}for(let[k,z]of out)if(!z)out.delete(k);return out;}
const add=(v,w)=>{for(let[k,z]of w)v.set(k,(v.get(k)||0n)+z);for(let[k,z]of v)if(!z)v.delete(k);return v;},dot=(a,b)=>{let z=0n;for(let[k,x]of a)z+=x*(b.get(k)||0n);return z;};
const piU=3141592653589793238462643383280n,gap=71952321451760n,F=ceil(100n*piU*10n**12n,9n*gap);
let rows={},out={D:String(D),p:"959921364904/1000000000000",gap:"71.952321451760",piU:String(piU),fsumUpper:String(F),rows};
for(let name of ['same','charge','spin']){
let vv=[];for(let [dx,dy]of [[1,0],[0,1]]){let v=new Map;for(let s=0;s<2;s++)for(let t=0;t<2;t++){if(name==='same'&&s!==t)continue;let w=rho(rho(q0,dx,dy,s),-dx,-dy,t);if(name==='spin'&&s!==t)for(let[k,z]of w)w.set(k,-z);add(v,w);}vv.push(v);}
let self=dot(vv[0],vv[0]),cross=dot(vv[0],vv[1]),mu0=dot(q0,vv[0]);if(mu0!==6n||mu0!==dot(q0,vv[1])||self!==dot(vv[1],vv[1]))throw Error('sym');
let M=(name==='same'?9n:18n)*D,mu=D/3n,muU=ceil(D,3n),trace=ceil(up(e*D)*M,D);
let r={mu:String(mu0),self:String(self),cross:String(cross),sizes:vv.map(v=>v.size),trace:[String(mu>trace?mu-trace:0n),String(muU+trace)]};
for(let [mode,v]of [['single',4n*(self-36n)],['star',2n*self+2n*cross-144n]]){
let c=ceil(up(e*v*D),36n),over=muU+2n*c+ceil(e*(M-mu),D),under=mu-2n*c-ceil(e*muU,D);
let a=root(p*D)/3n-c,orient=a>0n?3n*a*a/D:0n,low=orient>under?orient:under>0n?under:0n;
r[mode]={lo:String(low),hi:String(over),oriented:String(orient),directLo:String(under),crossUpper:String(c)};}
const l=BigInt(r.star.lo),s=BigInt(r.single.lo),w=F-l,ws=F-s;
Object.assign(r,{final:[String(l),String(F)],sameFidelitySingle:[String(s),String(F)],sameFidelityTrace:[0,String(F)],starWidth:String(w),singleWidth:String(ws),traceReductionGte25:4n*w<=3n*F,singleReductionGte25:4n*w<=3n*ws});
if(name==='same')r.pair=[String((l-D)/8n-1n),String((F-D)/8n+1n)];
if(name==='spin')r.isotropicPair=[String(3n*(l-D)/17n-1n),String(3n*(F-D)/17n+1n)];
rows[name]=r;
}
const old=171113800187183966n*10n**12n,l=BigInt(rows.charge.final[0]);Object.assign(out,{actions,chargeOldLower:String(old),chargeLowerGain:String(l-old),chargeGate:l>=D/5n,samePairGate:50n*(F-D)<=-8n*D,starSamePairFiniteNormGate:50n*(BigInt(rows.same.star.hi)-D)<=-8n*D});return out;}
const result=run();result.pi45=piGuard();console.log(JSON.stringify(result,null,2));