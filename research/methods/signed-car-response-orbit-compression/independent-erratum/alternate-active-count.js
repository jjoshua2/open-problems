function independently(L,w,depth,square){
const N=square?L*L:L,ok=(x,m)=>{if(!x)throw Error(m)},mod=a=>(a%L+L)%L,bits=Array.from({length:N},(_,i)=>1n<<BigInt(i)),pc=x=>{x=x>>>0;let r=0;while(x){x&=x-1;r++}return r},pop=x=>pc(Number(x&0xffffffffn))+pc(Number(x>>32n)),edges=[];let seed=0n;for(let i=0;i<N;i++){let x=i%L,y=(i-x)/L;if((x+y)%2===0)seed|=bits[i];let j=square?y*L+mod(x-1):mod(x-1);edges.push([i,j]);if(square)edges.push([i,mod(y-1)*L+x])}
let B=edges.map(([i,j])=>{let b=bits[i],c=bits[j],lo=Math.min(i,j),hi=Math.max(i,j),m=0n;for(let k=lo+1;k<hi;k++)m|=bits[k];return{b,c,m}});
let dist=new Map([[seed,0]]),front=[seed],counts=[];
for(let d=0;d<depth;d++){let next=[];for(let a of front)for(let {b,c} of B)if(!!(a&b)!==!!(a&c)){let t=a^b^c;if(!dist.has(t)){dist.set(t,d+1);next.push(t)}}front=next}
const genP= square?[
Array.from({length:N},(_,i)=>mod(i%L+2)+L*((i/L)|0)),
Array.from({length:N},(_,i)=>mod(i%L+1)+L*mod(((i/L)|0)+1)),
Array.from({length:N},(_,i)=>mod(-(i%L))+L*((i/L)|0)),
Array.from({length:N},(_,i)=>((i/L)|0)+L*(i%L))
]:[Array.from({length:N},(_,i)=>mod(i+2)),Array.from({length:N},(_,i)=>mod(-i))];
let group=new Map,identity=Array.from({length:N},(_,i)=>i),todo=[identity];group.set(identity.join(),identity);while(todo.length){let a=todo.pop();for(let g of genP){let p=a.map(i=>g[i]),k=p.join();if(!group.has(k)){group.set(k,p);todo.push(p)}}}ok(group.size===(square?256:32),'group order');
function make(p){let inv=bits.map((_,i)=>{let s=0n;for(let j=i+1;j<N;j++)if(p[i]>p[j])s|=bits[j];return s}),table=[];for(let byte=0;byte<Math.ceil(N/8);byte++){let t=[];for(let x=0;x<256;x++){let im=0n,par=0n;for(let j=0;j<8&&8*byte+j<N;j++)if(x&(1<<j)){im|=bits[p[8*byte+j]];par^=inv[8*byte+j]}t.push([im,par])}table.push(t)}
return a=>{let m=0n,p=0n,x=a;for(let t of table){let [b,c]=t[Number(x&255n)];m|=b;p^=c;x>>=8n}return[m,pop(a&p)%2?-1:1]}}
let gens=genP.map(p=>{let f=make(p),[s,c]=f(seed);ok(s===seed,'seed fixed');return{f,c}}),all=new Map,orbits=[],lookup=new Map(w.orbits.map(o=>[BigInt(o.rep),o])),nulls=[];
for(let [a,d] of dist){if(all.has(a))continue;let orbit=new Map([[a,1]]),q=[a],zero=false;for(let i=0;i<q.length;i++){let b=q[i],p=orbit.get(b);for(let {f,c}of gens){let [t,s]=f(b),v=p*s*c;ok(dist.get(t)===d,'distance invariant');if(orbit.has(t)){if(orbit.get(t)!==v)zero=true}else{orbit.set(t,v);q.push(t)}}}
let rep=q.reduce((a,b)=>a<b?a:b),phase=orbit.get(rep),o=lookup.get(rep),id=orbits.length;if(zero){ok(!o,'null present');nulls.push({rep:String(rep),n:q.length})}else{ok(o&&o.n===q.length,'witness orbit');orbits.push({rep,n:q.length,coeff:BigInt(o.coeff),depth:d})}for(let t of q){let s=zero?0:orbit.get(t)*phase;all.set(t,{id,sign:s,depth:d,zero,coeff:zero?0n:BigInt(o.coeff)*BigInt(s)})}}
ok(all.size===dist.size&&orbits.length===lookup.size,'coverage');
for(let d=0;d<=depth;d++){let states=0,nonzero=0,norb=0;for(let [a,x]of dist)if(x<=d)states++;for(let o of orbits)if(o.depth<=d){nonzero++;norb++}for(let o of nulls)if(dist.get(BigInt(o.rep))<=d)norb++;counts.push({orbits:norb,states,nonzero})}
let Hrep=[],sizes=orbits.map(o=>o.n);for(let {rep}of orbits){let C=0,m=new Map;for(let{b,c,m:mask}of B){let a1=!!(rep&b),a2=!!(rep&c);if(a1&&a2)C++;if(a1===a2)continue;let t=all.get(rep^b^c);if(!t||t.zero)continue;let sg=pop(rep&mask)%2?1:-1;m.set(t.id,(m.get(t.id)||0)+sg*t.sign)}let i=Hrep.length;m.set(i,(m.get(i)||0)+4*C);Hrep.push(m)}
let G=0n,H=0n,qedges=0,qactive=0;for(let i=0;i<orbits.length;i++){let a=orbits[i].coeff,n=BigInt(sizes[i]);G+=n*a*a;for(let[j,h]of Hrep[i]){if(i!==j&&h){qedges++;if(a!==0n&&orbits[j].coeff!==0n)qactive++;ok(sizes[i]*h===sizes[j]*(Hrep[j].get(i)||0),'weighted Hermiticity')}H+=n*a*BigInt(h)*orbits[j].coeff}}
let fullG=0n,fullH=0n,fullEdges=0,nonnull=0,activeEdges=0,activeMasks=0;for(let [a,v]of all){if(v.zero)continue;nonnull++;ok(pop(a)===N/2,'rank');let C=0,c=v.coeff;if(c!==0n)activeMasks++;fullG+=c*c;for(let{b,c:bb,m}of B){let a1=!!(a&b),a2=!!(a&bb);if(a1&&a2)C++;if(a1===a2)continue;let t=all.get(a^b^bb);if(!t||t.zero)continue;fullEdges++;if(c!==0n&&t.coeff!==0n)activeEdges++;fullH+=c*t.coeff*BigInt(pop(a&m)%2?1:-1)}fullH+=4n*BigInt(C)*c*c}
ok(fullG===G&&fullH===H&&String(G)===w.norm&&String(H)===w.num,'exact G/H');return{counts,group:group.size,nulls,nonnull,qedges,qactive,fullEdges,activeEdges,activeMasks,G:String(G),H:String(H),zeroCoefficients:orbits.filter(o=>o.coeff===0n).length}}
