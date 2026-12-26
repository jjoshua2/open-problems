function alternate(w){
const ok=(x,m)=>{if(!x)throw Error(m)},edges=[];for(let x=0;x<6;x++)for(let y=0;y<6;y++){let i=6*y+x;edges.push([i,6*y+(x+1)%6],[i,6*((y+1)%6)+x])}
function count(a){return edges.reduce((s,[i,j])=>s+a[i]*a[j],0)}
function hist(a){ok(a.length===36&&a.every(x=>x===0||x===1)&&a.reduce((s,x)=>s+x,0)===13,'mask');let C=count(a),h=Array(7).fill(0),signs={positive:0,negative:0};for(let [u,v]of edges)if(a[u]!==a[v]){let i=a[u]?u:v,j=a[u]?v:u,b=a.slice();b[i]=0;b[j]=1;let d=count(b)-C;ok(d>=-3&&d<=3,'delta');h[d+3]++;
let parity=a.slice(Math.min(i,j)+1,Math.max(i,j)).reduce((s,x)=>s+x,0)%2;signs[parity?'negative':'positive']++}ok(h.reduce((s,x)=>s+x,0)===52-2*C,'hop census');return{C,h,signs}}
let M=Array.from({length:10},()=>Array(10).fill(0)),witness=[];for(let c=0;c<10;c++){let r=hist(w.policy[c].a);ok(r.C===c&&r.h.every((x,i)=>x===w.policy[c].h[i]),'policy');M[c][c]=100-10*c;for(let d=-3;d<=3;d++)if(c+d>=0&&c+d<10)M[c][c+d]+=r.h[d+3];witness.push(r)}
let v=w.v.map(BigInt),margins=M.map((row,i)=>String(100000n*row.reduce((s,x,j)=>s+BigInt(x)*v[j],0n)-11430703n*v[i]));ok(margins.every(x=>BigInt(x)>0n)&&v.every(x=>x>0n),'strict subeigen');
let controls=w.controls.map(hist),values=controls.map(({C,h})=>{let denom=9n**3n*25n**3n,num=BigInt(10*C)*denom;for(let d=-3;d<=3;d++)num-=BigInt(h[d+3])*9n**BigInt(3+d)*25n**BigInt(3-d);ok(125n*num<-1854n*denom,'split');let gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,g=gcd(num,denom);return (num/g)+'/'+(denom/g)});
return{witness,M,margins,controls,values}}
function independentCounts(Cmax){
let bit=(x,i)=>(x>>i)&1,P=Array(64).fill(0),H=Array(64).fill(0),J=Array.from({length:64},()=>Array(64).fill(0));
for(let a=0;a<64;a++){for(let i=0;i<6;i++){P[a]+=bit(a,i);H[a]+=bit(a,i)*bit(a,(i+1)%6)}for(let b=0;b<64;b++)for(let i=0;i<6;i++)J[a][b]+=bit(a,i)*bit(b,i)}
let seen=new Set,orbits=[],cnt=Array(Cmax+1).fill(0),s=Cmax+1,index=(l,n,c)=>(l*14+n)*s+c;
for(let a=0;a<64;a++){if(seen.has(a))continue;let orb=new Set,x=a;for(let r=0;r<6;r++){orb.add(x);seen.add(x);x=((x<<1)&63)|(x>>5)}orbits.push(orb.size);
let old=new Float64Array(64*14*s);if(H[a]<=Cmax)old[index(a,P[a],H[a])]=1;
for(let depth=1;depth<6;depth++){let next=new Float64Array(old.length);for(let l=0;l<64;l++)for(let n=0;n<=13;n++)for(let c=0;c<=Cmax;c++){let w=old[index(l,n,c)];if(!w)continue;for(let b=0;b<64;b++){let nn=n+P[b],cc=c+H[b]+J[l][b];if(nn<=13&&nn+6*(5-depth)>=13&&cc<=Cmax)next[index(b,nn,cc)]+=w}}old=next}
for(let l=0;l<64;l++)for(let c=0;c+J[l][a]<=Cmax;c++)cnt[c+J[l][a]]+=orb.size*old[index(l,13,c)]}
if(cnt.some(x=>!Number.isSafeInteger(x)))throw Error('count range');return{orbits,cnt}}
