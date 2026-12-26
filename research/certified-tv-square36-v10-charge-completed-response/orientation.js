function run(w){
 const edges=[];for(let y=0;y<6;y++)for(let x=0;x<6;x++)for(let [dir,i,j] of [[0,6*y+x,6*y+(x+1)%6],[1,6*y+x,6*((y+1)%6)+x]]){let l=Math.min(i,j),h=Math.max(i,j),a=1n<<BigInt(l),b=1n<<BigInt(h); edges.push([dir,a,b,a|b,b-a*2n]);}
 function parity(x){let p=0;while(x){x&=x-1n;p^=1;}return p;}
 function C(s){let c=0;for(let [d,a,b,ab] of edges)if((s&ab)===ab)c++;return c;}
 function each(s,cb){for(let [d,a,b,ab,between] of edges){let q=s&ab;if(q===a||q===b)cb(s^ab,parity(s&between)?1n:-1n,d);}}
if(edges.length!==72||new Set(edges.map(e=>String(e[3]))).size!==72)throw Error('geometry');if(!Array.isArray(w.states)||!Array.isArray(w.coeff)||w.states.length!==5920||w.coeff.length!==5920)throw Error('seed shape');
 for(let s of w.states){let b=BigInt(s),n=0;if(b<0n||b>=1n<<36n)throw Error('mask range');while(b){b&=b-1n;n++;}if(n!==13)throw Error('fixed 13 required');}
  let v=new Map(w.states.map((s,i)=>[BigInt(s),BigInt(w.coeff[i])]));if(v.size!==5920)throw Error('seed size');
 let rx=new Map,ry=new Map,cc=new Map;const inc=(m,k,a)=>m.set(k,(m.get(k)||0n)+a);
 for(let [s,a] of v)each(s,(t,sgn,d)=>{if(!v.has(t))inc(d?ry:rx,t,-sgn*a);});
 let hist={};for(let m of [rx,ry])for(let [s,a] of m){if(!a){m.delete(s);continue;}let c=cc.get(s);if(c===undefined){c=C(s);cc.set(s,c);}if(840%(1+c))throw Error('C denominator');m.set(s,a*BigInt(840/(1+c)));}
 for(let [s,c] of cc)hist[c]=(hist[c]||0)+1;
 const vec=[v,rx,ry];const g=Array.from({length:3},()=>Array(3).fill(0n)), h=g.map(a=>a.slice()),D=g.map(a=>a.slice()),K=g.map(a=>a.slice());
 const union=new Map;for(let i=0;i<3;i++)for(let [s,a] of vec[i]){if(!union.has(s))union.set(s,Array(3).fill(0n));union.get(s)[i]=a;}
 let links=0;for(let [s,a] of union){let c=cc.get(s);if(c===undefined)c=C(s);for(let i=0;i<3;i++)for(let j=0;j<3;j++){let p=a[i]*a[j];g[i][j]+=p;D[i][j]+=BigInt(c)*p;}
 each(s,(t,sgn)=>{let b=union.get(t);if(!b)return;links++;for(let i=0;i<3;i++)for(let j=0;j<3;j++)K[i][j]+=sgn*a[i]*b[j]});}
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){h[i][j]=K[i][j]+10n*D[i][j];if(g[i][j]!==g[j][i]||K[i][j]!==K[j][i])throw Error('symmetry');}
 if(g[0][0]!==BigInt(w.D)||h[0][0]!==BigInt(w.num))throw Error('seed mismatch');
 const stringify=x=>x.map(r=>r.map(String));return {size:vec.map(m=>m.size),union:union.size,links,hist,G:stringify(g),H:stringify(h),D:stringify(D),K:stringify(K)};}
module.exports=run;
