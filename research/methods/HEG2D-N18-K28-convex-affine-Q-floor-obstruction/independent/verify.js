function independent(){const S=10n**12n,P=10n**20n,ceil=(a,b)=>{if(a<0n||b<=0n)throw Error("ceil");return(a+b-1n)/b},gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,add=(a,b)=>{let n=a[0]*b[1]+b[0]*a[1],d=a[1]*b[1],g=gcd(n,d);return[n/g,d/g]},mult=(a,c)=>[a[0]*c,a[1]];
function atan(n,m){let a=[0n,1n];for(let j=0;j<m;j++)a=add(a,[j%2?-1n:1n,BigInt(2*j+1)*n**BigInt(2*j+1)]);return a}
let p1=add(mult(atan(5n,40),16n),mult(atan(239n,41),-4n)),p2=add(mult(atan(5n,41),16n),mult(atan(239n,40),-4n)),pl=p1[0]*P/p1[1],pu=ceil(p2[0]*P,p2[1]);function root(x){if(x<2n)return x;let q=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(q+x/q)/2n;if(z>=q)return q;q=z}}
let ll=root(18n*pl*P),lu=root(18n*pu*P)+1n,k=100n*pl*S/(9n*P),vu=ceil(10n*S*P,ll),vl=10n*S*P/lu,self=-ceil(9n*3900264921n*vu,10n**9n);


const assert=(x,m)=>{if(!x)throw Error(m)},norm=x=>x.reduce((a,b)=>a+b*b,0),sub=(x,y)=>x.map((v,i)=>v-y[i]),plus=(x,y)=>x.map((v,i)=>v+y[i]),R=10,B=2*R+1,N=B*B,enc=(x,s)=>s*N+(x[0]+R)*B+x[1]+R,dec=o=>{let s=Math.floor(o/N),v=o%N;return{s,p:[Math.floor(v/B)-R,v%B-R]}},key=x=>String.fromCharCode(...x);
let occ=[];for(let s=0;s<2;s++)for(let i=0;i<N;i++){let o=s*N+i;if(norm(dec(o).p)<=2)occ.push(o)}assert(occ.length===18&&occ.reduce((s,o)=>s+norm(dec(o).p),0)===24,'HF');
let cand=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)if(x*x+y*y<=6)cand.push([x,y]);
let halves=[];function choose(i,out,K,m){if(out.length===9){halves.push({out,K,m});return}if(K>16)return;for(let j=i;j<=cand.length-(9-out.length);j++){let p=cand[j],kk=K+norm(p);if(kk<=16)choose(j+1,[...out,p],kk,plus(m,p))}}choose(0,[],0,[0,0]);
let P0=new Set,hist={};for(let p of halves)for(let q of halves){let K=p.K+q.K,m=plus(p.m,q.m);if(K<=28&&m[0]===0&&m[1]===0){let v=[...p.out.map(x=>enc(x,0)),...q.out.map(x=>enc(x,1))].sort((a,b)=>a-b);P0.add(key(v));hist[K]=(hist[K]||0)+1}}assert(P0.size===33&&hist[24]===1,'P0 census');
let set=new Set(occ),rads=new Map,amp=d=>{if(!rads.has(d)){let r=root(BigInt(d)*P*P);rads.set(d,[vl*P/(r+1n),ceil(vu*P,r)])}return rads.get(d)},ku=ceil(100n*pu*S,9n*P),diagHi=24n*ku-9n*3900264919n*vl/10n**9n,target=721980000000000n,aL=k*19n/20n,aH=ceil(ku*19n,20n),b=-132364080000000n;
let children=new Set,zero=0,inside=0,positive=0,negative=0,g=0n,der=0n,byK={};
for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){let p=dec(occ[i]),q=dec(occ[j]),same=p.s===q.s;if(same)diagHi-=amp(norm(sub(p.p,q.p)))[0];let rest=occ.filter((_,u)=>u!==i&&u!==j);
for(let x=-R-p.p[0];x<=R-p.p[0];x++)for(let y=-R-p.p[1];y<=R-p.p[1];y++){let r=[x,y],u=plus(p.p,r),w=sub(q.p,r);if(w.some(t=>Math.abs(t)>R))continue;let A=enc(u,p.s),W=enc(w,q.s);if(A>=W||set.has(A)||set.has(W))continue;let d=norm(r),e=norm(sub(u,q.p));assert(d>0&&(!same||e>0),'transfer');if(same&&d===e){zero++;continue}let [l,h]=amp(d),sg=1;if(same){let [L,H]=amp(e);let lo=l>H?l-H:L>h?L-h:0n,hi=h-L>H-l?h-L:H-l;l=lo;h=hi;sg=e>d?1:-1}
let tmp=rest.slice(),sign=(i+j-1)%2?-1:1;for(let o of [W,A]){let t=tmp.findIndex(v=>v>o);if(t<0)t=tmp.length;if(t%2)sign=-sign;tmp.splice(t,0,o)}
let kc=tmp.reduce((s,o)=>s+norm(dec(o).p),0),mom=tmp.reduce((s,o)=>plus(s,dec(o).p),[0,0]),ky=key(tmp);assert(mom.every(x=>x===0),'momentum');if(P0.has(ky)){assert(kc===28,'P inside');inside++;continue}assert(kc>=30&&!children.has(ky),'Q K/dup');children.add(ky);if(sign*sg>0)positive++;else negative++;byK[kc]=(byK[kc]||0)+1;
let K=BigInt(kc),dl=aL*K+b-target,dh=aH*K+b-target,deltaHi=ceil(ku*K,20n)-200000000000000n-b;assert(dl>0n&&dh>=dl,'den');g+=l*l/dh;der+=deltaHi>=0n?-ceil(h*h*deltaHi,dl*dl):l*l*(-deltaHi)/(dh*dh)
}}
let gap05=aL-ceil(ku*4n,5n),gap1=aL-ceil(ku*9n,10n);
let result={count:children.size,g:String(g),derLower:String(der),gapAt30:[String(30n*gap05+b-12463830000000n),String(30n*gap1+b+80425440000000n)],slopeGap:[String(gap05),String(gap1)],diagHi:String(diagHi),optimisticMargin:String(diagHi-target-g)};
assert(result.count===45528&&der>0n&&BigInt(result.optimisticMargin)<0n&&inside===32&&gap05>0n&&gap1>0n,'obstruction');
return{result,census:{P0:P0.size,hist,halfCount:halves.length,inside,zero,positive,negative,byK},constants:{pi:[String(pl),String(pu)],L0:[String(ll),String(lu)],k:String(k),ku:String(ku),vu:String(vu),vl:String(vl),aL:String(aL),aH:String(aH),b:String(b)}}}

const fs=require('fs'),crypto=require('crypto');const b=fs.readFileSync(process.argv[2]);if(crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex')!=='ce34b5dbcc8f7ea78ba907d8124db983a54d6029')throw Error('author rows SHA');const r=independent();if(JSON.stringify(r.result)!==JSON.stringify(JSON.parse(b)))throw Error('exact mismatch');console.log(JSON.stringify(r,null,2));