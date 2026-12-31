const fs=require('fs'),assert=require('assert'),crypto=require('crypto'),{groupBuild,verifyBlock,trial,ray}=require('./alternate.js');
const root='../j05_singlet_precision_author',base=root+'/archive',load=p=>JSON.parse(fs.readFileSync(base+'/'+p));
const start=Date.now(),deadline=Number(process.env.DEADLINE_MS),b=groupBuild(8),split=groupBuild(8,true),t=load('author/trials.json');
assert(b.words.length===12870&&b.total===12870&&b.out.length===36&&split.total===199&&split.out.length===2);
const A=split.out.find(d=>d.r===0),B=split.out.find(d=>d.r===4);assert(A.n===107&&B.n===92);
const old=load('independent/rows.json'),prior=load('author/receipt.json').rows;assert(old.length===39&&prior.length===39);
const fi=JSON.parse(fs.readFileSync(root+'/factor-index.json'));assert(fi.length===39);
let done=[],entries=0,weighted=0,direct=0,serializedEntries=0;
function check(id){
 let rec=load('author/rows/'+id+'.json'),d=id.startsWith('A-')?A:id.startsWith('B-')?B:b.out[Number(id.slice(3))],tt=Date.now();
 assert.deepStrictEqual(d.rep,rec.rep);assert.deepStrictEqual(d.metric.slice(0,d.n),rec.norm);
 let lift=rec.lift||[],v=verifyBlock(d,rec,lift),expect=old.find(x=>x.id===id);assert.deepStrictEqual({id,...v},expect);
 if(id==='A-C2'||id==='B-C2')assert(lift.length===1&&rec.cut===-8128);
 else assert(lift.length===0);
 if(id==='A-L0')assert(rec.cut===-8468);else if(id==='B-L1')assert(rec.cut===-8149);else assert(rec.cut===-8128);
 // Current frozen serialized proof arrays are data, not code; independently
 // reconstruct exact M and verify every Q Gram residual R from their bytes.
 const f=fi.find(x=>x.id===id),n=d.m,F=f.F,c=rec.controls[0];assert(f.m===n&&f.n===n*(n+1)/2&&F===c.F);
 let data={};for(let k of ['Q','M','R']){let z=fs.readFileSync(root+'/'+f.files[k].path);assert(z.length===f.files[k].bytes&&crypto.createHash('sha256').update(z).digest('hex')===f.files[k].sha256);data[k]=z;}
 assert(data.Q.length===4*f.n&&data.M.length===8*f.n&&data.R.length===8*f.n);
 let Q=Array.from({length:n},(_,i)=>new Int32Array(i+1)),mx=0,jj=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let q=data.Q.readInt32LE(4*jj++);Q[i][j]=q;mx=Math.max(mx,Math.abs(q));}
 assert(mx===c.max&&n*mx*mx<2**52);
 let weights=c.weighted?c.weighted.q.map(BigInt):Array(n).fill(1n),plain=Array(n).fill(0n),wr=Array(n).fill(0n);jj=0;
 for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
  const z=BigInt(100*d.A[i][j]-(i===j?8*rec.cut*d.metric[i]:0))+lift.reduce((s,w)=>s+BigInt(w[i])*BigInt(w[j]),0n);
  assert(z===data.M.readBigInt64LE(8*jj));
  let dot=0;for(let k=j;k>=0;k--)dot+=Q[i][k]*Q[j][k];assert(Number.isSafeInteger(dot));
  let rr=z*BigInt(F)*BigInt(F)-BigInt(dot);assert(rr===data.R.readBigInt64LE(8*jj++));
  if(i===j){plain[i]+=rr;wr[i]+=rr*weights[i];}else{let z=rr<0n?-rr:rr;plain[i]-=z;plain[j]-=z;wr[i]-=z*weights[j];wr[j]-=z*weights[i];}
 }
 let pm=plain.reduce((x,y)=>x<y?x:y),wm=wr.reduce((x,y)=>x<y?x:y);assert(String(pm)===v.plain&&String(wm)===v.weighted&&wm>0n&&wr.every((x,i)=>String(x)===v.weightRows[i]));
 assert(weights.every(x=>x>0n));serializedEntries+=jj;entries+=v.entries;if(v.weightedUsed)weighted++;else direct++;
 done.push({id,...v,serializedEntries:jj,serializedPass:true});let sec=(Date.now()-tt)/1000;console.log(id,n,sec);return sec;
}
const first=check('A-L0'),heavy=check('C2-10'),forecast=2*Math.max(first,heavy)*37+120;assert(forecast<(deadline-Date.now())/1000);console.log('forecast',forecast,'remaining',(deadline-Date.now())/1000);
for(let r of prior)if(!done.some(x=>x.id===r.id))check(r.id);
assert(done.length===39&&entries===1105577&&serializedEntries===entries&&weighted===27&&direct===12);
fs.writeFileSync('psd.json',JSON.stringify({rows:done,entries,serializedEntries,weighted,direct,first,heavy,forecast,elapsed:(Date.now()-start)/1000},null,2));
// New exact moment consumption, distinct full scatter and reverse action.
function map(w,op){if(op==='f')return 65535^w;let y=0;for(let i=0;i<16;i++)if(w>>i&1){let x=i&3,z=i>>2;if(op==='tx')x++;else if(op==='ty')z++;else if(op==='x')x=-x;else if(op==='y')z=-z;else if(op==='s')[x,z]=[z,x];y|=1<<((x&3)+4*(z&3))}return y}
let all=[],vectors={};
for(let [label,d,sw] of [['A',A,1],['B',B,-1]]){
 let q=trial(b,d,t[label].q),y=Array(65536).fill(0n),z=Array(65536).fill(0n),N=0n,H=0n,H2=0n,links=0,nonzero=0;
 for(let w of b.words){N+=q[w]*q[w];if(q[w])nonzero++;
  for(let [op,sg]of [['tx',1],['ty',1],['x',1],['y',1],['s',sw],['f',1]])assert(q[map(w,op)]===BigInt(sg)*q[w]);
  let diag=0n;for(let [i,j,tt]of b.bonds){let f=BigInt(tt);if(((w>>i)^(w>>j))&1){diag-=f;y[w^(1<<i)^(1<<j)]+=2n*f*q[w];links++;}else diag+=f;}
  y[w]+=diag*q[w];for(let i=0;i<16;i++)if(!(w>>i&1)){let p=w|(1<<i);z[p]+=q[w];}
 }
 let plus=0n;for(let v of z)plus+=v*v;assert(plus===0n);
 for(let w of b.words){H+=q[w]*y[w];H2+=y[w]*y[w];}
 assert(String(N)===t[label].N&&String(H)===t[label].H&&N>0n);
 let ref=load('independent/trial.json').find(v=>v.k===label);assert(ref.N===String(N)&&ref.H===String(H)&&ref.plusNorm==='0'&&ref.links===links);
 let h2b=0n;for(let w of b.words){let v=0n;for(let [i,j,tt]of b.bonds){let f=BigInt(tt);if(((w>>i)^(w>>j))&1)v+=f*(-y[w]+2n*y[w^(1<<i)^(1<<j)]);else v+=f*y[w];}h2b+=q[w]*v;}assert(h2b===H2);
 all.push({label,N:String(N),H:String(H),H2:String(H2),H2direct:String(h2b),plusNorm:String(plus),links,nonzero,words:b.words.length});
 fs.writeFileSync('full-'+label+'.tsv',b.words.map(w=>w+'\t'+q[w]+'\t'+y[w]).join('\n')+'\n');vectors[label]={q,y};
}
let ov=0n,cross=0n;for(let w of b.words){ov+=vectors.A.q[w]*vectors.B.q[w];cross+=vectors.A.q[w]*vectors.B.y[w]};assert(ov===0n&&cross===0n);
fs.writeFileSync('moments.json',JSON.stringify(all,null,2));console.log('all exact moments',all);
