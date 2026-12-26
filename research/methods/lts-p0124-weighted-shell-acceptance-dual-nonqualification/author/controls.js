function exactControl(){
const max=(a,b)=>a>b?a:b,den=8n;
let rows=[];for(let w=0n;w<=den;w++){let x=5n*w-2n*max(0n,4n*w-den); // gain numerator / 2den
if(x>10n)throw Error('dual cap');rows.push({w:String(w)+'/8',gain:String(x)+'/16'})}
if(rows[2].gain!=='10/16'||rows[8].gain!=='-8/16')throw Error('control');
let o1=5n,o2=0n; // /8; derivative 5/2−4*5/8=0
if(20n-4n*o1-o2!==0n)throw Error('dual gradient');
let shell=[{s:1n,t:1n,occS:1n,occT:1n},{s:1n,t:3n,occS:1n,occT:0n},{s:3n,t:3n,occS:0n,occT:0n}],p=3n;
let selected=shell.filter(x=>(x.s>x.t?x.s-x.t:x.t-x.s)<p&&p<x.s+x.t).map(x=>String(1n-x.occS-x.occT));if(selected.some(x=>BigInt(x)<0n))throw Error('high p sign');
return{rows,dual:["5/8","0/1"],dualUpper:"5/8",highP:"3>2K, K=1",selected}
}