
function literalAudit(){
 const A=(x,m)=>{if(!x)throw Error(m)},N=4,labels=[0,1,2,3],modes=Array.from({length:8},(_,i)=>i);
 function pop(m){return m.toString(2).replaceAll('0','').length}
 function apply(m,a,create){let o=[];for(let i=0;i<8;i++)if(m&(1<<i))o.push(i);let idx=o.indexOf(a);
  if(create){if(idx>=0)return null;let l=o.filter(x=>x<a).length;return[m|(1<<a),l%2?-1:1]}else{if(idx<0)return null;return[m^(1<<a),idx%2?-1:1]}}
 const out=[];
 for(let mode of [(i,s)=>2*i+s,(i,s)=>i+4*s])for(let AP of [false,true]){
 let lab=(m,i)=> (m>>mode(i,0)&1)+2*(m>>mode(i,1)&1),occD=m=>[0,1,2,3].filter(i=>lab(m,i)===3).length,states=[];
 for(let m=0;m<256;m++)if([0,1].every(s=>[0,1,2,3].filter(i=>m>>mode(i,s)&1).length===2))states.push(m);
 let trans=0,change=0,keep=0,unique=new Map,counts=new Map,dmask=m=>[0,1,2,3].reduce((v,i)=>v|((lab(m,i)===0||lab(m,i)===3)?1<<i:0),0);
 for(let m of states){let key=[occD(m),dmask(m)].join(',');counts.set(key,(counts.get(key)||0)+1);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)if((i-j+N)%N===1||(j-i+N)%N===1)for(let s of [0,1]){
  let q=apply(m,mode(j,s),false);if(!q)continue;let u=apply(q[0],mode(i,s),true);if(!u)continue;
  let m2=u[0],sign=q[1]*u[1]*(AP&&Math.abs(i-j)===3?-1:1);A(sign===1||sign===-1,'CAR sign');trans++;
  let d=occD(m2)-occD(m);if(d){change++;A(Math.abs(d)===1,'D step');let other=1<<(1-s),a=lab(m,i),b=lab(m,j);A(Boolean(a&other)!==Boolean(b&other),'cross opposite projectors');
   let pair=[i,j].map(k=>[lab(m,k),lab(m2,k)]),holes=pair.filter(([a,b])=>a===0||b===0),doubles=pair.filter(([a,b])=>a===3||b===3);A(holes.length===1&&doubles.length===1&&holes[0]!==doubles[0],'unique orientations');
  }else{keep++;let dm=dmask(m),dn=dmask(m2);A(pop(dm^dn)===2,'mask step');A(pop(dm)===pop(dn),'fixed rank');let key=m+':'+dn;A(!unique.has(key),'unique label move');unique.set(key,m2)}
 }}
 let choose=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return a};
 for(let [key,c] of counts){let [d,m]=key.split(',').map(Number);A(pop(m)===2*d&&c===choose(2*d,d)*choose(4-2*d,2-d),'fiber count')}
 out.push({AP,ordering:mode(1,0)===2?'site':'spin',stateCount:states.length,trans,change,keep,fiberRows:counts.size})}
 let star=[];
 for(let z of [2,4])for(let s of [0,1])for(let bit of [0,1]){
 let full=1<<(2*z),applyN=(m,i,create)=>{let sign=(pop(m&((1<<i)-1))&1)?-1:1;if(Boolean(m&(1<<i))===create)return null;return [m^(1<<i),sign]};
 const op=(m,adj)=>Array.from({length:z},(_,j)=>{if((m>>(2*j+1-s)&1)!==bit)return null;let v=applyN(m,2*j+s,adj);return v?[v[0],v[1]*(j===z-1?-1:1)]:null}).filter(Boolean);
 for(let m=0;m<full;m++){let v=new Map;for(let k of [false,true])for(let [n,a] of op(m,k))for(let [o,b] of op(n,!k))v.set(o,(v.get(o)||0)+a*b);let d=Array.from({length:z},(_,j)=>(m>>(2*j+1-s)&1)===bit?1:0).reduce((x,y)=>x+y,0);A((v.get(m)||0)===d,'star diagonal');for(let [o,x] of v)if(o!==m)A(x===0,'star offdiag')}
 star.push({z,s,bit,full})}
 // Integer rank-one-label density PT, independent two-copy coefficient extraction.
 function ptControl(R,D){let labels=[0,1,2,3],comp=[3,2,1,0],s=labels.reduce((a,i)=>a+R[i][i]*R[comp[i]][comp[i]],0);
 let mat=Array.from({length:16},()=>Array(16).fill(0));for(let i of labels)for(let j of labels){let v=R[i][j]*R[comp[i]][comp[j]];mat[4*j+i][4*i+j]=v;}
 let weighted=0;for(let i of labels){A(mat[5*i][5*i]===R[i][i]*R[comp[i]][comp[i]],'diag');for(let j=i+1;j<4;j++){let x=4*i+j,y=4*j+i;A(mat[x][x]===0&&mat[y][y]===0&&mat[x][y]===mat[y][x],'PT pair');weighted+=Math.abs(mat[x][y])}}
 let norm=Array.from({length:4},(_,i)=>R[i][i]).reduce((a,b)=>a+b,0);A(norm===D,'trace');return{success:s,weighted,den:D*D}
 }
 let sym=ptControl([[2,1,1,1],[1,2,1,1],[1,1,2,1],[1,1,1,2]],8),asym=ptControl([[4,1,0,0],[1,4,0,1],[0,0,0,0],[0,1,0,4]],12);A(sym.weighted===6&&asym.weighted===0,'filter control');
 return {out,star,sym,asym}
}

console.log(JSON.stringify(literalAudit(),null,2));
