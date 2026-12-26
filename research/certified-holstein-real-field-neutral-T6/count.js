// Exact integer rooted multiset and weighted walk kernels. Node.js.
'use strict';
const dirs=[ [1,0],[-1,0],[0,1],[0,-1] ];
const max=14,side=40,root=20*side+20,delta=[side,-side,1,-1],edges=new Uint8Array(side*side*4),taken=new Uint8Array(edges.length),vert=new Uint8Array(side*side),word=new Int16Array(max+1),stack=new Int16Array(max+1),tkeys=new Int16Array(max),fact=[1];
for(let i=1;i<=max;i++) {fact.push(fact[i-1]*i);if(!Number.isSafeInteger(fact[i]))throw Error('unsafe factorial');}
const low={};
for(let m of [2,4,6,8,10,12,14]){
 let counts=new Map(),num=0,accepted=0;
 // Canonical Euler traversal: choose least available directed edge, pop
 // completed vertices, reverse output. Accept only the unique tour.
 function canonical(){let sp=0,nt=0,pos=m,ok=true;stack[0]=root;
  while(sp>=0){let v=stack[sp],d=0;for(;d<4;d++){let k=v*4+d;if(taken[k]<edges[k])break;}
   if(d===4){if(word[pos--]!==v){ok=false;break;}sp--;}
   else{let k=v*4+d;taken[k]++;tkeys[nt++]=k;stack[++sp]=v+delta[d];}}
  for(let i=0;i<nt;i++)taken[tkeys[i]]--;return ok&&pos===-1;}
 function go(v,k,den,n){let x=Math.floor(v/side)-20,y=v%side-20;if(Math.abs(x)+Math.abs(y)>m-k)return;
  if(k===m){if(v!==root)throw Error('not return');num++;if(!canonical())return;accepted++;
   if(!Number.isSafeInteger(den)||fact[m]%den!==0)throw Error('unsafe denominator');let w=fact[m]/den;
   if(!Number.isSafeInteger(w)||w*den!==fact[m])throw Error('unsafe weight');
   counts.set(n,(counts.get(n)||0n)+BigInt(w));return;}
  for(let d=0;d<4;d++){let ki=v*4+d,w=v+delta[d],c=++edges[ki],cv=vert[w]++;word[k+1]=w;go(w,k+1,den*c,n+(cv===0?1:0));vert[w]--;edges[ki]--;}}
 word[0]=root;vert[root]=1;go(root,0,1,1);vert[root]=0;
 // square plane closed-return count binom(m,m/2)^2
 let choose=fact[m]/fact[m/2]**2;if(num!==choose**2)throw Error('return census');
 low[m]={count:accepted,walks:num,den:String(fact[m]),byN:Array.from(counts.entries()).sort((a,b)=>a[0]-b[0]).map(([n,x])=>[n,String(x)])};
 console.error('rooted',m,num,accepted);
}
const kernels={};
for(let B of [2,4,6,8,10,12]){
 if(!Number.isSafeInteger((4**B)*fact[B]))throw Error('unsafe aggregate');
 let K=new Map(),counts=new Map(),verts=new Map([[16*32+16,1]]);
 function visit(x,y,k,den){if(k===B){let key=x+','+y+','+String(verts.size-1);
  if(!Number.isSafeInteger(den)||fact[B]%den)throw Error('unsafe denominator');
  let w=fact[B]/den;if(!Number.isSafeInteger(w)||w*den!==fact[B])throw Error('unsafe weight');
  K.set(key,(K.get(key)||0)+w);return;}
  for(let d=0;d<4;d++){let key=((x+16)*32+(y+16))*4+d,c=counts.get(key)||0;counts.set(key,c+1);
   let u=x+dirs[d][0],v=y+dirs[d][1],pk=(u+16)*32+v+16,cv=verts.get(pk)||0;verts.set(pk,cv+1);
   visit(u,v,k+1,den*(c+1));
   if(cv)verts.set(pk,cv);else verts.delete(pk);
   if(c)counts.set(key,c);else counts.delete(key);}}
 visit(0,0,0,1);let arr=Array.from(K.entries());if(arr.some(x=>!Number.isSafeInteger(x[1])))throw Error('unsafe bucket');
 kernels[B]={den:fact[B],entries:arr};console.error('kernel',B,arr.length);
}
console.log(JSON.stringify({low,kernels}));
