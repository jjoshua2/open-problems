// Node standard library; no network. Run from bundle directory: node independent-check.cjs
const fs=require('node:fs'), crypto=require('node:crypto'), path=require('node:path');
const root=__dirname;
function need(t,m){if(!t)throw Error(m)}
function get(name){return fs.readFileSync(path.join(root,name))}
function blobsha(buf){return crypto.createHash('sha1').update('blob '+buf.length+'\0').update(buf).digest('hex')}
function pinned(name,sha){const r=get(name);need(blobsha(r)===sha,'blob drift '+name);return JSON.parse(r.toString('utf8'))}
const refs=pinned('author/manifest.json','0ad9dd5323c70da3d76b0805b9861602105cc20c');
for(const [key,filename] of Object.entries({README:'README.md',checker:'checker.cjs',rows:'rows.json',index:'index.json',source:'source.json'}))
  need(blobsha(get('author/'+filename))===refs.refs[key],key+' drift');
const index=pinned('author/index.json',refs.refs.index);
const authorRows=pinned('author/rows.json',refs.refs.rows);
const W={weak:[],strong:[]}, S=new Set();
for(const {name,start,rows,sha} of index){
  need(Object.hasOwn(W,name)&&!S.has(sha)&&W[name].length===start,'chunk identity/cursor');
  const a=pinned('author/witness/'+sha+'.json',sha); S.add(sha);
  need(a.length===rows&&a.every(s=>typeof s==='string'&&/^[1-9][0-9]*$/.test(s)),'chunk rows');
  W[name].push(...a.map(BigInt));
}
need(S.size===46&&Object.values(W).every(a=>a.length===33649),'count');
// Independent radix-20 key and explicit nested enumeration.
const p=[1,20,400,8000,160000], map=new Map(), ket=[];
for(let a=0;a<=18;a++)for(let b=0;b<=18-a;b++)for(let c=0;c<=18-a-b;c++)for(let d=0;d<=18-a-b-c;d++)for(let e=0;e<=18-a-b-c-d;e++){
  const n=[a,b,c,d,e], k=n.reduce((s,v,j)=>s+v*p[j],0), N=a+b+c+d+e,kmod=(a+2*b+3*c+4*d+5*e)%6;
  map.set(k,ket.length);ket.push({n,k,N,d:N+[-2,-1,1,2,1,-1][kmod]});
}
need(ket.length===33649&&map.size===ket.length,'enumeration');
const fac=[1n];for(let i=1;i<=18;i++)fac.push(fac.at(-1)*BigInt(i));
const x=1000000000000n, configs=[['weak',x,9n*x,-2471477664240n,-2471477664238n],['strong',1414213562370n,5700000000000n,-3000756231017n,-3000756231014n]];
function gcd(a,b){if(a<0n)a=-a;while(b)[a,b]=[b,a%b];return a}
const results=configs.map(([name,G,T,L,U],i)=>{
 const q=W[name], B=6n*x*x,C=G*G, threshold=L*B+C*x, gap=T*B-threshold;
 need(gap>0n&&19n*B>5n*C&&17n*x>=T&&(17n*x-T)**2n*B>=380n*C*x*x,'unproved complement or gap');
 const ext=new Map();let upward=0,boundary=0;
 const H=ket.map(({n,k,N,d},i)=>{
  let h=BigInt(d)*B*q[i];
  for(let j=0;j<5;j++){const up=k+p[j], down=k-p[j];
   if(n[j])h-=B*BigInt(n[j])*q[map.get(down)];
   if(N<18){h-=C*q[map.get(up)];upward++}
   else {let z=ext.get(up)??{f:0n,count:0};z.f+=BigInt(n[j]+1)*q[i];z.count++;ext.set(up,z);}
  }if(N===18)boundary++;return h;
 });
 let min=null, bad=0, opp=0, count=0,norm=0n,E=0n;
 const Eopp=U*B+C*x,Sopp=T*B-Eopp;need(Sopp>0n,'negative control gap');
 const weights=Array.from({length:19},(_,n)=>C**BigInt(n)*B**BigInt(18-n));
 for(const [i,{n,k,N}] of ket.entries()){
  let y=0n;if(N===18)for(let j=0;j<5;j++){const z=ext.get(k+p[j]);y+=z.f;count+=z.count}
  const d=(x*H[i]-threshold*q[i])*gap-C*x*x*B*y;
  if(d<0n)bad++;if(min===null||d<min)min=d;
  if((x*H[i]-Eopp*q[i])*Sopp-C*x*x*B*y<0n)opp++;
  const f=n.reduce((w,j)=>w*fac[j],1n);need(fac[18]%f===0n,'noninteger weight');
  const weight=weights[N]*(fac[18]/f);norm+=weight*q[i]**2n;E+=weight*q[i]*(H[i]-C*q[i]);
 }
 const den=B*norm,gcd0=gcd(E,den),num0=E/gcd0,den0=den/gcd0;
 need(bad===0&&opp>0&&E*x>L*den&&E*x<=U*den,'certificate refusal');
 const author=authorRows[i];need(BigInt(author.num)*den===E*BigInt(author.den)&&min===BigInt(author.min)&&opp===author.swappedBad&&count===author.schlinks&&upward===author.lowlinks,'author ratio/counter mismatch');
 return {name,g:{num:String(G),den:String(x)},L:String(L),U:String(U),denominator:String(x),rows:ket.length,boundary,extRows:ext.size,paths:count,internalUp:upward,negativeRows:bad,upperAsLowerBad:opp,min:String(min),rayleighNum:String(num0),rayleighDen:String(den0),rayleighTrunc24:String(num0*10n**24n/den0),complementTailMarginNum:String((17n*x-T)**2n*B-380n*C*x*x),schurGapNum:String(gap)};
});
console.log(JSON.stringify(results,null,2));
