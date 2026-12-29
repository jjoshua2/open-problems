function audit(halfRef,quarterRef,zeroRef,summary){
const B=256n,ck=(a,m)=>{if(!a)throw Error(m)},abs=a=>a<0n?-a:a,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function mtx(diag,L){return Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>i===j?diag[i]-BigInt(L):Math.abs(i-j)===1?-B:Math.abs(i-j)===7?B:0n))}
function decode(n,q){let a=[];for(let i=0;i<8;i++){a.unshift(n%q);n=Math.floor(n/q)}return a}
let perm=[];for(let k=0;k<8;k++)for(let s of [1,-1])perm.push(Array.from({length:8},(_,i)=>(k+s*i+80)%8));
const enc=(a,q)=>a.reduce((s,i)=>s*q+i,0),canon=(a,q)=>Math.min(...perm.map(p=>enc(p.map(i=>a[i]),q)));let gaugeChecks=0;
let link=(i,j)=>Math.abs(i-j)===1?-1:Math.abs(i-j)===7?1:0;
for(let p of perm){let sig=[1];for(let i=0;i<7;i++)sig.push(sig[i]*link(p[i],p[i+1])*link(i,i+1));for(let i=0;i<8;i++){ck(sig[i]*sig[(i+1)%8]*link(p[i],p[(i+1)%8])===link(i,(i+1)%8),'gauge');gaugeChecks++}}
function polyDet(A){let n=A.length,dp=new Map([[0,[1n]]]);for(let i=0;i<n;i++){let next=new Map;for(let [m,v]of dp)for(let j=0;j<n;j++)if(!(m&(1<<j))&&(A[i][j]!==0n||i===j)){let d=0;for(let k=j+1;k<n;k++)if(m&(1<<k))d++;let sg=d%2?-1n:1n,z=m|(1<<j),u=next.get(z)||Array(i+2).fill(0n);for(let k=0;k<v.length;k++){u[k]+=sg*v[k]*A[i][j];if(i===j)u[k+1]+=sg*v[k]}next.set(z,u)}dp=next}return dp.get((1<<n)-1)||Array(n+1).fill(0n)}
function det(A){let M=A.map(r=>r.slice()),prev=1n,sg=1n,n=M.length;for(let i=0;i<n-1;i++){let j=i;while(j<n&&M[j][i]===0n)j++;if(j===n)return 0n;if(j!==i){[M[i],M[j]]=[M[j],M[i]];sg=-sg}let p=M[i][i];for(let j=i+1;j<n;j++)for(let k=i+1;k<n;k++){let v=p*M[j][k]-M[j][i]*M[i][k];ck(v%prev===0n,'det division');M[j][k]=v/prev}prev=p}return sg*M[n-1][n-1]}
function congruence(A){let M=A.map(r=>r.slice()),negative=0,zero=0;
 while(M.length){let n=M.length,j=M.findIndex((r,i)=>r[i]!==0n),p,rest;
 if(j>=0){p=M[j][j];if(p<0n)negative++;rest=Array.from({length:n},(_,i)=>i).filter(i=>i!==j);M=rest.map(i=>rest.map(k=>abs(p)*M[i][k]-(p>0n?1n:-1n)*M[i][j]*M[j][k]));}
 else{let j=-1,k=-1;for(let a=0;a<n&&j===-1;a++)for(let b=a+1;b<n;b++)if(M[a][b]!==0n){j=a;k=b;break}if(j===-1){zero+=n;break}p=M[j][k];negative++;rest=Array.from({length:n},(_,i)=>i).filter(i=>i!==j&&i!==k);M=rest.map(i=>rest.map(t=>abs(p)*M[i][t]-(p>0n?1n:-1n)*(M[i][j]*M[k][t]+M[i][k]*M[j][t])))}
 if(M.length){let d=0n;for(let r of M)for(let v of r)d=gcd(d,v);if(d>1n)M=M.map(r=>r.map(v=>v/d))}
 }return{negative,zero}
}
let zeros=[],context=null,detChecks=0;
for(let diag of [Array(8).fill(0n),[0n,3n,7n,-9n,4n,5n,-10n,11n],Array.from({length:8},(_,i)=>-144n*BigInt(2*(i%4)+1))])for(let l of [-2048,-512,-144,0,256,2048]){let A=mtx(diag,l);ck(det(A)===polyDet(A)[0],'independent determinant');detChecks++}
function inertia(diag,lambda){
 let A=mtx(diag,lambda),M=A.map(r=>r.slice()),prev=1n,negative=0;
 // Fraction-free symmetric dense congruence, no special cycle determinant recurrence.
 for(let i=0;i<8;i++){let p=M[i][i];if(!p){let r=congruence(A),v=[[1n]];for(let j=1;j<=8;j++)v.push(polyDet(A.slice(0,j).map(row=>row.slice(0,j))));let orders=v.map(a=>a.findIndex(x=>x!==0n)),leading=v.map((a,j)=>String(a[orders[j]])),signs=leading.map(x=>BigInt(x)>0n?1:-1),k=0;for(let j=1;j<=8;j++)if(signs[j]!==signs[j-1])k++;
 ck(k===r.negative,'epsilon vs pivot congruence');zeros.push({context,lambda,orders,leading,signs});return r.negative}
 if((p<0n)!==(prev<0n))negative++;
 for(let j=i+1;j<8;j++)for(let k=j;k<8;k++){let w=p*M[j][k]-M[j][i]*M[i][k];ck(w%prev===0n,'Bareiss division');M[j][k]=M[k][j]=w/prev}prev=p
 }return negative;
}
ck(inertia(Array(8).fill(0n),0)===4,'free');
function arm(q,ref){let hist=new Map,valid=0;for(let n=0;n<q**8;n++){let a=decode(n,q),s=a.reduce((x,y)=>x+y,0);if(s<4*q-8||s>4*q)continue;valid++;let c=canon(a,q);hist.set(c,(hist.get(c)||0)+1)}
let tests=0,start=zeros.length,rows=[],best=Infinity,bestMask=null;for(let [mask,orbit]of [...hist].sort((a,b)=>a[0]-b[0])){let a=decode(mask,q),diag=a.map(x=>-BigInt(576/q)*BigInt(2*x+1)),cache=new Map;context={q,mask};let test=x=>{if(!cache.has(x)){tests++;cache.set(x,inertia(diag,x))}return cache.get(x)};ck(test(-2048)===0&&test(2048)===8,'bracket');let lowers=[],cert=[];for(let k=0;k<4;k++){let l=-2048,u=2048;while(u-l>1){let m=Math.floor((u+l)/2);if(test(m)<=k)l=m;else u=m}ck(test(l)<=k&&test(l+1)>k,'eig tick');lowers.push(l);cert.push([test(l),test(l+1)])}let constantTicks=576*a.reduce((s,i)=>s+i*(i+1),0)/(q*q),lowerTicks=lowers.reduce((s,i)=>s+i,constantTicks);if(lowerTicks<best){best=lowerTicks;bestMask=mask}rows.push({mask,orbit,lowers,cert,constantTicks,lowerTicks})}
ck(JSON.stringify(rows)===JSON.stringify(ref),'all rows');return {q,cells:q**8,valid,reps:hist.size,tests,zeroTests:zeros.length-start,best,bestMask,bestBins:decode(bestMask,q)}
}
let half=arm(2,halfRef),quarter=arm(4,quarterRef);ck(JSON.stringify(zeros)===JSON.stringify(zeroRef),'all epsilon cases');
let gap=BigInt(quarter.best)*10n**12n/256n+11388161391493n,result={gaugeChecks,detChecks,half,quarter,matchedTicks:quarter.best-half.best,strictGapFloor12:String(gap),primary:quarter.best*100>=-1120*256,stretch:quarter.best>=-11*256,matched:(quarter.best-half.best)*100>=5*256};ck(JSON.stringify(result)===JSON.stringify(summary),'summary');return{summary:result,zeroCases:zeros,halfRows:halfRef,quarterRows:quarterRef}
}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),r=x=>JSON.parse(fs.readFileSync(x));console.log(JSON.stringify(audit(r('half-rows.json'),r('quarter-rows.json'),r('zero-cases.json'),r('summary.json')),null,2))}
