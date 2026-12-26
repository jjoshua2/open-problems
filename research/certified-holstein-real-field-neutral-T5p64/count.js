// Exact integer rooted multiset and weighted walk kernels. Node.js.
'use strict';
const dirs=[ [1,0],[-1,0],[0,1],[0,-1] ];
const max=14,side=40,root=20*side+20,delta=[side,-side,1,-1],edges=new Uint8Array(side*side*4),taken=new Uint8Array(edges.length),vert=new Uint8Array(side*side),word=new Int16Array(max+1),stack=new Int16Array(max+1),tkeys=new Int16Array(max),fact=[1];
for(let i=1;i<=max;i++) {fact.push(fact[i-1]*i);if(!Number.isSafeInteger(fact[i]))throw Error('unsafe factorial');}
const low={};
for(let m of [2,4,6,8,10,12,14]){
 let counts=new Map(),degreeCounts=new Map(),num=0,accepted=0;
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
   counts.set(n,(counts.get(n)||0n)+BigInt(w));let used=0;for(let d=0;d<4;d++)if(vert[root+delta[d]])used++;if(used<1||used>4)throw Error('root neighbor');let key=n+','+used;degreeCounts.set(key,(degreeCounts.get(key)||0n)+BigInt(w));return;}
  for(let d=0;d<4;d++){let ki=v*4+d,w=v+delta[d],c=++edges[ki],cv=vert[w]++;word[k+1]=w;go(w,k+1,den*c,n+(cv===0?1:0));vert[w]--;edges[ki]--;}}
 word[0]=root;vert[root]=1;go(root,0,1,1);vert[root]=0;
 // square plane closed-return count binom(m,m/2)^2
 let choose=fact[m]/fact[m/2]**2;if(num!==choose**2)throw Error('return census');
 low[m]={count:accepted,walks:num,den:String(fact[m]),byN:Array.from(counts.entries()).sort((a,b)=>a[0]-b[0]).map(([n,x])=>[n,String(x)]),byNK:Array.from(degreeCounts.entries()).sort((a,b)=>a[0].localeCompare(b[0])).map(([nk,x])=>[nk,String(x)])};
 console.error('rooted',m,num,accepted);
}

// Ordered last-exit block kernels. Coordinate direction 0 is chosen as missing neighbor.
const kernels={};
for(const B of [2,4,6,8,10,12]){
 const maps=Array.from({length:3},()=>new Map()),ec=new Uint8Array(4096),vc=new Uint8Array(1024),last=new Int8Array(1024);last.fill(-1);const done=new Uint8Array(1024),ds=[32,-32,1,-1];let n=1,root=16*32+16,vis=0,wt=Array(3).fill(0);vc[root]=1;
 function rec(v,k,den){if(k===B){let x=Math.floor(v/32)-16,y=v%32-16,w=fact[B]/den,key=x+","+y+","+(n-1);if(!Number.isSafeInteger(w)||w*den!==fact[B])throw Error("fact");
  function add(i){maps[i].set(key,(maps[i].get(key)||0)+w);wt[i]+=w;}
  add(0);if(!done[root]&&!vc[root+ds[0]])add(1);if(!done[v]&&!vc[v+ds[0]])add(2);vis++;return;}
 if(done[v])return;let prev=last[v];for(let d=0;d<4;d++){let w=v+ds[d],l=v*4+d,m=++ec[l],c=vc[w]++;if(!c)n++;last[v]=d;done[v]=d<prev;rec(w,k+1,den*m);last[v]=prev;done[v]=0;if(!--vc[w])n--;ec[l]--;}}
 if(!Number.isSafeInteger(4**B*fact[B]))throw Error('global weight bound');
 rec(root,0,1);if(!wt.every(Number.isSafeInteger))throw Error("unsafe");
 const arr=maps.map(x=>Array.from(x.entries()));for(let a of arr)if(a.some(x=>!Number.isSafeInteger(x[1])))throw Error("unsafe");
 kernels[B]={den:fact[B],all:arr[0],first:arr[1],last:arr[2],accepted:vis,weight:wt};console.error('kernel',B,vis,wt);
}
console.log(JSON.stringify({low,kernels}));
