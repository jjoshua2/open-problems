function geometry(sel){
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a),rows=[];
for(let [ns,[a,b]] of Object.entries(sel.geomPairs)){let n=Number(ns),d=a*a+a*b+b*b;if(d!==n)throw Error('det');const g=gcd(a,b),smith=[g,d/g];let residues=new Set;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let x=((a+b)*i+b*j)%n,y=((-b*i+a*j)%n+n)%n;residues.add(x+','+y)}if(residues.size!==n)throw Error('index');
let counts=Array(4).fill(Math.floor(n/4));for(let i=0;i<n%4;i++)counts[i]++;let chars=[1,2,3].map(k=>counts.reduce((s,x,i)=>s+((i&k)===3?1:(i&k)?-1:1)*x,0));let num=chars.reduce((s,x)=>s+x*x,0);if(num!==4*counts.reduce((s,x)=>s+x*x,0)-n*n)throw Error('char');
 rows.push({n,smith,index:residues.size,halfGridIndex:4*n,counts,chars,balancedOdd:num+'/'+3*n*n,evenQ:1})}
return rows
}