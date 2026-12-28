function audit(prior, author){
const S=10n**15n, floor=(n,d)=>n<0n?-((-n+d-1n)/d):n/d,ceil=(n,d)=>-floor(-n,d);
const calc=(a,b)=>[floor(a,b),ceil(a,b)];
const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);
const cs=[[1,1,1,1,1,1],[2,1,-1,-2,-1,1],[2,-1,-1,2,-1,-1],[1,-1,1,-1,1,-1]],sn=[[0,1,1,0,-1,-1],[0,1,-1,0,1,-1]];
const weights=m=>{let s=Array.from({length:6},(_,i)=>m&(1<<i)?-1:1),w=[dot(s,cs[0])**2,(dot(s,cs[1])**2+3*dot(s,sn[0])**2)/2,(dot(s,cs[2])**2+3*dot(s,sn[1])**2)/2,dot(s,cs[3])**2];if(w.reduce((a,b)=>a+b,0)!==36||w.some(x=>!Number.isInteger(x)||x<0))throw Error('Parseval');return w};
const images=m=>{let o=new Set;for(let a of [1,-1])for(let b=0;b<6;b++){let r=0;for(let i=0;i<6;i++)if(m>>i&1)r|=1<<((a*i+b+6)%6);o.add(r);o.add(63-r)}return [...o]};
const rows=[], counts={primary:0,subtractionGate:0,numberGate:0,contrastGate:0,contrastStrict:0,contrastProvenFailure:0,secondary:0},classes={};
for(let m=1;m<=31;m++){let n=Array.from({length:6},(_,i)=>(m>>i)&1).reduce((a,b)=>a+b),w=weights(m),o=images(m),rep=Math.min(...o);if(o.some(x=>weights(x).join()!=w.join()))throw Error('D6');classes[rep]=o.length;let vals=[];
for(let d of prior){
let D=[[S/2n,S/2n],...d.controls.map(x=>x.direct.map(BigInt))],A=[[S/2n,S/2n],...d.controls.map(x=>x.subtraction.map(BigInt))],N=[[S/2n,S/2n],...d.controls.map(x=>[0n,BigInt(x.numberUpper)])];
for(let k=0;k<3;k++)if(D[k+1].join()!=d.stats.filter(x=>x.tag.includes('_P2'))[k].bounds.map(BigInt).join())throw Error('prior direct');
let numerator=(W,V,j)=>W.reduce((a,x,i)=>a+BigInt(x)*V[i][j],0n), pm=(V)=>[floor(S*18n-numerator(w,V,1),72n),ceil(S*18n-numerator(w,V,0),72n)],p=[floor(numerator(w,D,0),36n),ceil(numerator(w,D,1),36n)],margin=pm(D),subtractionMargin=pm(A),numberMargin=pm(N),W=[0,...w.slice(1)],den=BigInt(36-w[0]),contrastP=[floor(numerator(W,D,0),den),ceil(numerator(W,D,1),den)],th=BigInt(n*(6-n))*S,exactContrast=[floor(2n*den*th-36n*numerator(W,D,1),72n*den),ceil(2n*den*th-36n*numerator(W,D,0),72n*den)],contrastProductMargin=[floor(th,36n)-ceil(contrastP[1],2n),ceil(th,36n)-floor(contrastP[0],2n)];
if(contrastProductMargin[0]>exactContrast[0]||contrastProductMargin[1]<exactContrast[1])throw Error('contrast enclosure');
const stringify=x=>x.map(String),v={tag:d.tag,p:stringify(p),margin:stringify(margin),subtractionMargin:stringify(subtractionMargin),numberMargin:stringify(numberMargin),contrastP:stringify(contrastP),contrastProductMargin:stringify(contrastProductMargin),primary:margin[0]>=S/200n,subtractionGate:subtractionMargin[0]>=S/200n,numberGate:numberMargin[0]>=S/200n,contrastGate:contrastProductMargin[0]>=S/200n,contrastStrict:contrastProductMargin[0]>0n,contrastProvenFailure:contrastProductMargin[1]<=0n};
for(let k of Object.keys(counts))if(v[k])counts[k]++;vals.push(v)}
let diff=BigInt(vals[1].margin[0])-BigInt(vals[0].margin[1]),row={mask:m,n,w,rep,orbit:o.length,values:vals,contrastLower:String(diff),contrastGate:diff>=S/200n};if(row.contrastGate)counts.secondary++;if(JSON.stringify(row)!==JSON.stringify(author[m-1]))throw Error('mismatch '+m+JSON.stringify(row));rows.push(row)}
return {counts,classes,rows};
}
if(typeof require==='function'){let fs=require('fs');console.log(JSON.stringify(audit(JSON.parse(fs.readFileSync('prior-rows.json','utf8')),JSON.parse(fs.readFileSync('rows.json','utf8'))),null,2));}