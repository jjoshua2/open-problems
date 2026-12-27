function independent(){const S=10n**12n,P=10n**20n,ceil=(a,b)=>{if(a<0n||b<=0n)throw Error("ceil");return(a+b-1n)/b},gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,add=(a,b)=>{let n=a[0]*b[1]+b[0]*a[1],d=a[1]*b[1],g=gcd(n,d);return[n/g,d/g]},mult=(a,c)=>[a[0]*c,a[1]];
function atan(n,m){let a=[0n,1n];for(let j=0;j<m;j++)a=add(a,[j%2?-1n:1n,BigInt(2*j+1)*n**BigInt(2*j+1)]);return a}
let p1=add(mult(atan(5n,40),16n),mult(atan(239n,41),-4n)),p2=add(mult(atan(5n,41),16n),mult(atan(239n,40),-4n)),pl=p1[0]*P/p1[1],pu=ceil(p2[0]*P,p2[1]);function root(x){if(x<2n)return x;let q=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(q+x/q)/2n;if(z>=q)return q;q=z}}
let ll=root(26n*pl*P),lu=root(26n*pu*P)+1n,k=100n*pl*S/(13n*P),vu=ceil(10n*S*P,ll),vl=10n*S*P/lu,self=-ceil(13n*3900264921n*vu,10n**9n);
const R=10,B=2*R+1,N=B*B,enc=(x,s)=>s*N+(x[0]+R)*B+x[1]+R,dec=o=>{let s=Math.floor(o/N),v=o%N;return{s,p:[Math.floor(v/B)-R,v%B-R]}},norm=x=>x.reduce((a,b)=>a+b*b,0),sub=(x,y)=>x.map((v,i)=>v-y[i]),plus=(x,y)=>x.map((v,i)=>v+y[i]);let occ=[];for(let s=0;s<2;s++)for(let i=0;i<N;i++){let o=s*N+i;if(norm(dec(o).p)<=4)occ.push(o)}let kval=occ.reduce((x,o)=>x+norm(dec(o).p),0),assert=(x,m)=>{if(!x)throw Error(m)};assert(kval===56&&occ.length===26,"P");
let set=new Set(occ),rads=new Map,amp=d=>{if(!rads.has(d)){let r=root(BigInt(d)*P*P);rads.set(d,[vl*P/(r+1n),ceil(vu*P,r)])}return rads.get(d)};
let diag=56n*k+self,ku=ceil(100n*pu*S,13n*P),su=-(13n*3900264919n*vl/(10n**9n)),HF=56n*ku+su,terms=[],children=new Set,zero=0,positive=0,negative=0,byK={};
let pairCount=0,ss=0,os=0;
for(let i=0;i<26;i++)for(let j=i+1;j<26;j++){pairCount++;let [a,b]=[dec(occ[i]),dec(occ[j])],same=a.s===b.s;if(same){ss++;let [l,h]=amp(norm(sub(a.p,b.p)));diag-=h;HF-=l}else os++;let rest=occ.filter((_,u)=>u!==i&&u!==j);
for(let x=-R-a.p[0];x<=R-a.p[0];x++)for(let y=-R-a.p[1];y<=R-a.p[1];y++){let r=[x,y],u=plus(a.p,r),w=sub(b.p,r);if(w.some(t=>Math.abs(t)>R))continue;let A=enc(u,a.s),W=enc(w,b.s);if(A>=W||set.has(A)||set.has(W))continue;let d=norm(r),e=norm(sub(u,b.p));assert(d>0&&(!same||e>0),"pair transfer");if(same&&d===e){zero++;continue}let [l,h]=amp(d),v=h,sg=1;if(same){let [L,H]=amp(e);v=h-L>H-l?h-L:H-l;sg=e>d?1:-1}
let tmp=rest.slice(),sign=(i+j-1)%2?-1:1;for(let o of [W,A]){let t=tmp.findIndex(v=>v>o);if(t<0)t=tmp.length;if(t%2)sign=-sign;tmp.splice(t,0,o)}if(sign*sg>0)positive++;else negative++;
let kc=tmp.reduce((s,o)=>s+norm(dec(o).p),0),mom=tmp.reduce((s,o)=>plus(s,dec(o).p),[0,0]);assert(kc>=58&&mom.every(x=>x===0),"momentum K");let key=String.fromCharCode(...tmp);assert(!children.has(key),"duplicate");children.add(key);terms.push([BigInt(kc),v]);byK[kc]=(byK[kc]||0)+1
}}
assert(pairCount===325&&ss===156&&os===169,"pair census");
function check(donor,E){let L=donor===5?8677760000000n:-10641228000000n,f=BigInt(donor),a=k*(f-1n)/f,b=f*L,q=57n*a+b;
if(q<=E)return {donor,target:String(E),R,Qfloor:String(q),pass:false,reason:"entire Q floor insufficient"};
let finite=0n;for(let [K,A] of terms)finite+=ceil(A*A,a*K+b-E);let tail=0n;for(let m=9n;m<=128n;m++){let shell=(2n*m+1n)**2n-(2n*m-1n)**2n;assert(shell===8n*m,"shell");let den=a*(56n+2n*m*m-8n*m)+b-E;assert(den>0n,"tail");tail+=ceil(BigInt(pairCount)*vu*vu*shell,m*m*den)}
assert(a*(56n+129n*129n-8n*129n)+b-E>=0n&&2n*129n>8n,"analytic tail");
let oldTail=tail+ceil(153n*vu*vu*8n,a*2n*128n**2n);tail+=ceil(BigInt(pairCount)*vu*vu*8n,a*2n*128n**2n);
let margin=diag-E-finite-tail;return {donor,target:String(E),R,constants:{pi:[String(pl),String(pu)],L0:[String(ll),String(lu)],k:String(k),vu:String(vu),vl:String(vl),self:String(self),a:String(a),b:String(b)},Qfloor:String(q),diag:String(diag),count:children.size,zero,finite:String(finite),tail:String(tail),margin:String(margin),pass:margin>0n,originalTail:String(oldTail),correction:String(tail-oldTail)}
}
let p18lo=26n*pl*S/(3n*P)-26472816000000n,p18hi=ceil(26n*pu*S,3n*P)-26472816000000n;
return {census:{K:kval,spatial:occ.length/2,pairs:pairCount,ss,os,positive,negative,byK},controls:[5,10].flatMap(d=>[1131449878000000n,1143267902000000n].map(t=>check(d,t))),selected:[1145360000000000n,1145370000000000n].map(t=>check(5,t)),extras:{HFupper:String(HF),ku:String(ku),su:String(su),pole18:[String(p18lo),String(p18hi)]}}
}
if(typeof require!=='undefined'&&require.main===module){let z=independent(),a=JSON.parse(require('fs').readFileSync(process.argv[2],'utf8'));for(let k of ['controls','selected'])for(let i=0;i<z[k].length;i++){let {originalTail,correction,...v}=z[k][i];if(JSON.stringify(v)!==JSON.stringify(a[k][i]))throw Error('corrected mismatch '+k+i)}if(JSON.stringify(z.extras)!==JSON.stringify(a.extras))throw Error('HF');console.log(JSON.stringify(z,null,2))}
