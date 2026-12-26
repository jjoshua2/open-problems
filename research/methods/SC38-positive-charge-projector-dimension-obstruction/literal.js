function literal(){
const C=[-1,0,1], n=2,states=[[-1,0],[-1,1],[0,1]];
function rho(s,q){let D=new Map;for(let j=0;j<s.length;j++){let w=s[j]+q;if(s.includes(w))continue;let t=s.filter((_,i)=>i!==j),i=t.filter(a=>a<w).length;t.splice(i,0,w);let k=t.join(',');D.set(k,(D.get(k)||0)+((-1)**(i+j)));}return D;}
function entry(a,b,q){let A=rho(a,q),B=rho(b,q),v=0;for(let[k,x]of A)v+=x*(B.get(k)||0);return v;}
let rows=[];for(let q=1;q<=5;q++){let M=states.map(a=>states.map(b=>entry(a,b,q))),N=states.map(a=>states.map(b=>entry(a,b,-q)));if(JSON.stringify(M)!==JSON.stringify(N))throw Error('sign-pair');if(q>2&&M.some((r,i)=>r.some((x,j)=>x!==(i===j?n:0))))throw Error('outside');rows.push({q,M});}
// planted nonzero P0 Fermi reference two-spin 1D toy: two occupied orbitals per spin (4 electrons).
let pairs=states.flatMap(a=>states.map(b=>[a,b])),checks=0;
for(let q=1;q<=4;q++)for(let a of pairs)for(let b of pairs){function pairrho(t,q){let D=new Map;for(let i=0;i<2;i++)for(let [p,v] of rho(t[i],q)){let k=i===0?p+';'+t[1].join(','):t[0].join(',')+';'+p;D.set(k,(D.get(k)||0)+v);}return D;}function pairentry(a,b,q){let A=pairrho(a,q),B=pairrho(b,q),x=0;for(let[k,v] of A)x+=v*(B.get(k)||0);return x;}let v=pairentry(a,b,q),w=pairentry(a,b,-q);if(v!==w||q>2&&v!==(JSON.stringify(a)===JSON.stringify(b)?4:0))throw Error('species');checks++;}
return {rows,checks};
}