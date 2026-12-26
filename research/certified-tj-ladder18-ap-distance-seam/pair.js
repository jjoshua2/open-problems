function pairTJ(q,customSeams=null){
 const P=new Map(q.states.map((s,i)=>[s,BigInt(q.v[i])])),edges=q.edges,pc=x=>{let n=0;while(x){x&=x-1;n++}return n},add=(m,i,x)=>{let z=(m.get(i)||0n)+x;if(z)m.set(i,z);else m.delete(i)},nh=(n,i)=>(n>>(2*i))&3;
 function op(n,j,create){let b=1<<j;if(Boolean(n&b)===create)return null;if(create&&(n&(3<<(j&~1))))return null;return[n^b,pc(n&(b-1))%2?-1:1]}
 function apply(A,k){let [i,c]=k.split(':');i=Number(i);let R=new Map;for(let[n,x]of A){let s=nh(n,i),a=null;
 if(c==='n'){if(s)add(R,n,x);continue}if(c==='z'){if(s)add(R,n,(s===1?x:-x));continue}if(c==='p'||c==='m'){if(s===(c==='p'?2:1))add(R,n^(3<<(2*i)),x);continue}
 let spin=Number(c[1]),cre=c[0]==='c',u=op(n,2*i+spin,cre);if(!u)continue;let z=u[1];if(c[2]==='L')z*=pc(cre?n:u[0])%2?-1:1;add(R,u[0],BigInt(z)*x)}return R}
 function H(A){let R=new Map;for(let [n,x]of A){let h=0;for(let[i,j]of edges){let a=nh(n,i),b=nh(n,j);if(a&&b&&a!==b){h-=2;add(R,n^(3<<(2*i))^(3<<(2*j)),2n*x)}else if(!!a!==!!b){let src=a?i:j,dst=a?j:i,s=(a||b)===1?0:1,u=op(n,2*src+s,false),v=op(u[0],2*dst+s,true);add(R,v[0],BigInt(-8*u[1]*v[1])*x);}}add(R,n,BigInt(h)*x)}return R}
 function charge(A){let n=A.keys().next().value;if(n===undefined)return '-';return pc(n&87381)+','+pc(n&174762)} // interleaved 18 bits
 function dot(A,B){if(charge(A)!==charge(B))return 0n;if(A.size>B.size)[A,B]=[B,A];let z=0n;for(let[n,x]of A)z+=x*(B.get(n)||0n);return z}
 if(customSeams===null){if(P.size!==630||q.states.length!==630||[...P.keys()].some(n=>pc(n&87381)!==4||pc(n&174762)!==4||((n&(n>>1)&87381)!==0)))throw Error('fixed 4+4 projected seed');}let seams=customSeams??[];if(customSeams===null)for(let y=0;y<3;y++)seams.push([6+y,y,1],[y,6+y,-1]);let all=seams.map(([i,j,t])=>[[i+':z',j+':z',1n],[i+':n',j+':n',-1n],[i+':p',j+':m',2n],[i+':m',j+':p',2n],...[0,1].flatMap(s=>[[i+':c'+s+'L',j+':a'+s,BigInt(-8*t)],[i+':a'+s+'L',j+':c'+s,BigInt(-8*t)]])]);
 let A=[P],labels=['id'],idx=new Map([['id',0]]),vid=k=>{if(!idx.has(k)){idx.set(k,A.length);labels.push(k);A.push(apply(P,k))}return idx.get(k)};
 let basis=[[[0,0,1n]],...all.map(ts=>ts.map(([a,b,c])=>[vid(a),vid(b),-c]))],opkeys=[...new Set(all.flatMap(t=>t.flatMap(x=>x.slice(0,2))))],G=A.map(a=>A.map(b=>dot(a,b))),HA=A.map(H),HH=A.map(a=>HA.map(b=>dot(a,b))),M=new Map;
 for(let k of opkeys){let V=A.map(a=>apply(a,k)),z=A.map(a=>V.map(b=>dot(a,b)));M.set(k,z)}
 let gs=[],hs=[],h0s=[],ss=[];for(let i=0;i<basis.length;i++){let gr=[],hr=[],h0r=[],sr=[];for(let j=0;j<basis.length;j++){let g=0n,h=0n,u=0n;for(let[a,b,c]of basis[i])for(let[d,e,f]of basis[j]){let w=c*f;g+=w*G[a][d]*G[b][e];h+=w*(HH[a][d]*G[b][e]+G[a][d]*HH[b][e]);for(let [ka,kb,z] of all.flat())u+=w*z*M.get(ka)[a][d]*M.get(kb)[b][e];}gr.push(g);hr.push(h+u);h0r.push(h);sr.push(u)}gs.push(gr);hs.push(hr);h0s.push(h0r);ss.push(sr)}
 if(G[0][0]!==BigInt(q.G)||HH[0][0]!==BigInt(q.E)||!gs.every((r,i)=>r.every((x,j)=>x===gs[j][i]))||!hs.every((r,i)=>r.every((x,j)=>x===hs[j][i])))throw Error('matrix consistency');return{seams,labels,n:A.length,G:gs.map(r=>r.map(String)),H:hs.map(r=>r.map(String)),H0:h0s.map(r=>r.map(String)),seamH:ss.map(r=>r.map(String))}}
module.exports=pairTJ;
