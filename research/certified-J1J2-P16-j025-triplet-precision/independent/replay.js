const fs=require('fs'),assert=require('assert'),{auditAll,residual,runTrials}=require('./alternate.js');
const base='../j025_triplet_precision_author/archive',load=p=>JSON.parse(fs.readFileSync(base+'/'+p));
const start=Date.now(),deadline=Number(process.env.DEADLINE_MS),b=auditAll(),trial=load('author/trials.json'),screen=load('author/screen.json');
assert(b.dim===12870&&b.data.length===36);
const tr=runTrials(b,screen,trial);assert.deepStrictEqual(tr,load('independent/trial.json'));
const expected=Array.from({length:8},(_,i)=>load('independent/block-batch-'+(i+1)+'.json')).flat(),prior=load('author/receipt.json').rows;
assert(expected.length===39&&prior.length===39);
let done=[],entries=0,weighted=0,direct=0;
function check(id){
 let r=load('author/rows/'+id+'.json'),d=id.startsWith('A-')?b.A:id.startsWith('B-')?b.B:id.startsWith('T-')?b.T:b.data[Number(id.slice(3))],t=Date.now();
 let v=residual(d,r);assert.deepStrictEqual(JSON.parse(JSON.stringify(v)),expected.find(e=>e.id===id));
 assert(v.rows.at(-1).pass);entries+=v.rows.at(-1).entries;if(v.rows.at(-1).weighted)weighted++;else direct++;
 if(id==='A-C2'||id==='T-C2')assert(v.lift===1&&v.cut===-8978);
 else assert(v.lift===0);
 if(id==='A-L0')assert(v.cut===-9626);else if(id==='T-L1')assert(v.cut===-8999);else assert(v.cut===-8978);
 done.push(v);let sec=(Date.now()-t)/1000;console.log(id,v.m,sec);return sec;
}
const first=check('A-L0'),heavy=check('C2-10'),forecast=2*Math.max(first,heavy)*37+120;console.log('forecast',forecast,'remaining',(deadline-Date.now())/1000);assert(forecast<(deadline-Date.now())/1000);
for(let r of prior)if(!done.some(x=>x.id===r.id))check(r.id);
assert(done.length===39&&entries===1110210&&weighted===27&&direct===12);
fs.writeFileSync('psd.json',JSON.stringify({rows:done,entries,weighted,direct,forecast,first,heavy,elapsed:(Date.now()-start)/1000},null,2));
// Exact new moment consumer: independent scatter to complete M0 words.
const words=b.A.words, B=b.A.b;assert(words.length===12870);
let all=[];
function map(w,op){if(op==='f')return 65535^w;let y=0;for(let i=0;i<16;i++)if(w>>i&1){let x=i&3,z=i>>2;if(op==='tx')x++;else if(op==='ty')z++;else if(op==='x')x=-x;else if(op==='y')z=-z;else if(op==='s')[x,z]=[z,x];y|=1<<((x&3)+4*(z&3))}return y}
for(let [label,d,S] of [['A',b.A,0],['T',b.T,1]]){
 let q=Array(65536).fill(0n),y=Array(65536).fill(0n),z=Array(65536).fill(0n),t=trial[label];
 for(let w of words){let i=d.ix[w];if(i>=0){assert(d.ph[w]===0||d.ph[w]===2);q[w]=(d.ph[w]===0?1n:-1n)*BigInt(t.q[i])}}
 let N=0n,H=0n,H2=0n,links=0,nonzero=0;
 for(let w of words){N+=q[w]*q[w];if(q[w])nonzero++;
  for(let [op,sg]of [['tx',S?-1:1],['ty',S?-1:1],['x',1],['y',1],['s',1],['f',S?-1:1]])assert(q[map(w,op)]===BigInt(sg)*q[w]);
  let diag=0n;
  for(let t=0;t<2;t++){let f=t?5n:20n;for(let [i,j]of B[t]){if(((w>>i)^(w>>j))&1){diag-=f;y[w^(1<<i)^(1<<j)]+=2n*f*q[w];links++;}else diag+=f;}}
  y[w]+=diag*q[w];
  // M0->M+1->M0 direct S^- S^+: one raise then lower.
  for(let i=0;i<16;i++)if(!(w>>i&1)){let p=w|(1<<i);for(let j=0;j<16;j++)if(p>>j&1)z[p^(1<<j)]+=q[w]}
 }
 for(let w of words){assert(z[w]===BigInt(S*(S+1))*q[w]);H+=q[w]*y[w];H2+=y[w]*y[w];}
 assert(String(N)===t.N&&String(H)===t.H&&N>0n);
 // Explicit reverse action on Hq and dot with q verifies complete H^2.
 let h2b=0n;
 for(let w of words){let v=0n;for(let t=0;t<2;t++){let f=t?5n:20n;for(let[i,j]of B[t]){if(((w>>i)^(w>>j))&1)v+=f*(-y[w]+2n*y[w^(1<<i)^(1<<j)]);else v+=f*y[w];}}h2b+=q[w]*v}
 assert(h2b===H2);
 all.push({label,S,N:String(N),H:String(H),H2:String(H2),H2direct:String(h2b),links,nonzero,words:words.length});
 fs.writeFileSync('full-'+label+'.tsv',words.map(w=>w+'\t'+q[w]+'\t'+y[w]).join('\n')+'\n');
}
let qa=fs.readFileSync('full-A.tsv','utf8').trim().split('\n'),qt=fs.readFileSync('full-T.tsv','utf8').trim().split('\n');let inner=0n;
for(let i=0;i<qa.length;i++)inner+=BigInt(qa[i].split('\t')[1])*BigInt(qt[i].split('\t')[1]);assert(inner===0n);
fs.writeFileSync('moments.json',JSON.stringify(all,null,2));console.log('all new exact moments',all);
