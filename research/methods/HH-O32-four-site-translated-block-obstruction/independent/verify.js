function audit(input,expected){let S=10n**12n,ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,down=(a,b)=>a>=0n?a/b:(a-b+1n)/b,assert=(x,m)=>{if(!x)throw Error(m)},out=[],total=0,rows=0;
for(let c of input){let m=c.m,local=[],windows=[];for(let j=1-m;j<32;j++)windows.push(Array.from({length:32},(_,i)=>i).filter(i=>j<=i&&i<j+m));
let cover=[1,2,4].map(k=>Array.from({length:33-k},(_,i)=>windows.filter(w=>w.includes(i)&&w.includes(i+k-1)).length));assert(cover.every((a,j)=>a.every(v=>v===[m,m-1,m-3][j])),"cover");
let full=windows.filter(w=>w.length===m).length;assert(full===33-m,"full");for(let n=1;n<m;n++)assert(windows.filter(w=>w.length===n).length===2,"partial");
for(let r of c.rows){let n=r.n,q=new Map(r.support.map(([x,v])=>[x,BigInt(v)])),D=20n*BigInt(m),ns=0n,hs=0n,links=0,M=(1<<(2*n))-1;assert(q.size===r.support.length&&q.size>0,"support");total+=q.size;rows++;
let occ=x=>Array.from({length:2*n},(_,i)=>(x>>i)&1),charge=x=>Array.from({length:n},(_,i)=>x[i]+x[i+n]),event=a=>a.some((x,i)=>i+3<n&&(x===0||x===2)&&a[i+1]===2-x&&(a[i+2]===0||a[i+2]===2)&&a[i+3]===2-a[i+2]&&(c.kind==="either"||x===a[i+2]));
for(let [x,v] of q){assert(x>=0&&x<=M&&v>0n,"mask");let a=occ(x),b=occ(M^x);assert([a.slice(0,n),a.slice(n)].every((w,i)=>w.reduce((s,y)=>s+y,0)===r.sector[i]),"sector");assert(!event(charge(a))&&!event(charge(b)),"event");
let z=a.slice(0,n).reduce((s,j,i)=>s+(2*j-1)*(2*a[i+n]-1),0),zp=b.slice(0,n).reduce((s,j,i)=>s+(2*j-1)*(2*b[i+n]-1),0);assert(z===zp,"PH centered");ns+=v*v;hs-=27n*BigInt(m-1)*BigInt(z)*v*v;
 // Independent matrix pair contraction: compare occupation changes of each unordered support pair.
 for(let [y,w] of q){if(y<=x)continue;let b=occ(y),diff=a.map((v,i)=>v===b[i]?-1:i).filter(i=>i>=0);if(diff.length!==2)continue;let [i,j]=diff;if(j!==i+1||Math.floor(i/n)!==Math.floor(j/n)||a[i]===a[j])continue;
 let f=a[i]?i:j,t=a[i]?j:i,sign=a.slice(0,f).reduce((s,x)=>s+x,0);let tmp=a.slice();tmp[f]=0;sign+=tmp.slice(0,t).reduce((s,x)=>s+x,0);assert(sign%2===0,"CAR");let ca=occ(M^x),cf=ca[i]?i:j,ct=ca[i]?j:i,sg=ca.slice(0,cf).reduce((s,x)=>s+x,0);ca[cf]=0;sg+=ca.slice(0,ct).reduce((s,x)=>s+x,0);assert(sg%2===0,"PH CAR");hs-=2n*D*v*w;links+=2}
}
local.push({n,sector:r.sector,support:q.size,linksDirected:links,N:String(ns),Hnum:String(hs),den:String(D*ns),rayleighUpper12:String(ceil(hs*S,D*ns))})
}
let sum=windows.reduce((s,w)=>s+BigInt(local.find(x=>x.n===w.length).rayleighUpper12),0n),cap=-145600000000000n+ceil(sum,BigInt(m-1)),U=-194921700806017n;assert(cap<U,"cap");out.push({m,kind:c.kind,local,cover:[m,m-1,m-3],ceiling12:String(cap),upper12:String(U),shortfall12:String(U-cap)})}
assert(JSON.stringify(out)===JSON.stringify(expected),"row mismatch");assert(total===2100&&rows===26,"counts");
let sumMean=31n*175532639599n,mean=down(sumMean-4n*S,435n),prob=down(sumMean-4n*S,27n);assert(mean===3313820293n&&prob===53389326947n,"endpoints");
let pairs=0;for(let i=0;i<31;i++)for(let j=i+2;j<31;j++)pairs++;assert(pairs===435,"pair count");
let controls=0;for(let n=1;n<=12;n++)for(let x=0;x<3**n;x++){let v=x,a=[];for(let i=0;i<n;i++){a.push(v%3);v=Math.floor(v/3)}let bs=[[],[]];for(let i=0;i<n-1;i++)if(a[i]!==1&&a[i]+a[i+1]===2)bs[((a[i]===2?1:0)^(i%2))].push(i);let k=bs[0].length+bs[1].length,c=0;for(let b of bs)for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)if(b[j]-b[i]>=2)c++;assert(c>=Math.max(0,k-4)&& (c!==0||k<=4),"literal corollary");controls++}return {out,total,rows,corollary:{pairCount:pairs,meanPairLower12:String(mean),anyPairLower12:String(prob),literalTernaryControls:controls}}}
if(typeof module!=="undefined")module.exports=audit;
if(typeof require!=='undefined'&&require.main===module){let fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync(process.argv[2],'utf8')),JSON.parse(fs.readFileSync(process.argv[3],'utf8'))),null,2))}
