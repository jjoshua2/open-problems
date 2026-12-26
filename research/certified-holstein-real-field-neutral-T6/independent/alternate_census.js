'use strict';
const assert=require('assert');
const expected=JSON.parse(process.argv[1]);
const L=41,center=20*L+20,delta=[1,L,-1,-L],fac=[1];
for(let i=1;i<=14;i++)fac[i]=fac[i-1]*i;
function checkCount(m,st,all,accepted,hist){
 let e=expected.low[m];assert.equal(all,e.walks);assert.equal(accepted,e.count);assert.deepStrictEqual([...hist].sort((a,b)=>a[0]-b[0]).map(([n,v])=>[n,String(v)]),e.byN);
 if(st)assert.equal(st.size,accepted);
}
for(let m of [2,4,6,8,10,12,14]){
 let e=new Uint8Array(L*L*4),v=new Uint8Array(L*L),p=new Int16Array(m+1),stack=new Int16Array(m+1),done=new Uint8Array(e.length),used=new Int16Array(m),rev=new Int16Array(m+1);
 let all=0,acc=0,hist=new Map(),st=m<=8?new Set():null;
 function canonical(){
  let top=0,k=0,r=0;stack[0]=center;
  // Independently choose greatest available outgoing edge (not author's least).
  while(top>=0){
   let at=stack[top],d=3;while(d>=0 && done[at*4+d]===e[at*4+d])d--;
   if(d<0){rev[r++]=at;top--;}
   else{let id=at*4+d;done[id]++;used[k++]=id;stack[++top]=at+delta[d];}
  }
  for(let j=0;j<k;j++)done[used[j]]--;
  assert(k===m&&r===m+1);
  for(let j=0;j<=m;j++)if(rev[m-j]!==p[j])return false;
  return true;
 }
 function dfs(at,t,den,n){
  let x=at%L-20,y=Math.floor(at/L)-20;
  if(Math.abs(x)+Math.abs(y)>m-t)return;
  if(t===m){
   assert(at===center);all++;
   if(st){
    let ids=[];for(let j=0;j<e.length;j++)if(e[j])ids.push(j+':'+e[j]);
    st.add(ids.join(','));
   }
   if(!canonical())return;
   acc++;assert(Number.isSafeInteger(den)&&fac[m]%den===0);
   hist.set(n,(hist.get(n)||0n)+BigInt(fac[m]/den));return;
  }
  for(let d=0;d<4;d++){
   let i=at*4+d,nn=at+delta[d];e[i]++;v[nn]++;p[t+1]=nn;
   dfs(nn,t+1,den*e[i],n+(v[nn]===1?1:0));
   v[nn]--;e[i]--;
  }
 }
 v[center]=1;p[0]=center;dfs(center,0,1,1);
 checkCount(m,st,all,acc,hist);console.log('alternate multiset',m,all,acc,st?st.size:'reverse-direction canonical');
}
for(let m of [2,4,6,8,10,12]){
 let e=new Uint8Array(L*L*4),v=new Uint8Array(L*L),H=new Map(),N=0;
 assert(Number.isSafeInteger(4**m*fac[m]));
 function dfs(at,t,den,n){
  if(t===m){
   N++;let k=(at%L-20)+','+(Math.floor(at/L)-20)+','+(n-1);
   assert(Number.isSafeInteger(den)&&fac[m]%den===0);
   let a=(H.get(k)||0)+fac[m]/den;assert(Number.isSafeInteger(a));H.set(k,a);return;
  }
  for(let d=0;d<4;d++){
   let i=at*4+d,nn=at+delta[d];e[i]++;v[nn]++;
   dfs(nn,t+1,den*e[i],n+(v[nn]===1?1:0));v[nn]--;e[i]--;
  }
 }
 v[center]=1;dfs(center,0,1,1);
 assert(N===4**m);let ex=new Map(expected.kernels[m].entries);
 assert(H.size===ex.size);
 for(let [k,a] of H)assert.equal(a,ex.get(k));
 console.log('alternate endpoint/d weighted kernel',m,N,H.size);
}
console.log('ALL INDEPENDENT ROOTED MULTISET AND KERNEL CENSUSES PASS');
