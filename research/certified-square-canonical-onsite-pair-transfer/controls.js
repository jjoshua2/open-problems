function controls(){
const V=4,DIM=1<<(2*V);function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
function hop(x,i,cre){if(Boolean(x&(1<<i))===cre)return null;return [x^(1<<i),pop(x&((1<<i)-1))%2?-1:1]}
function b(x,i,cre){let a=hop(x,cre?i+V:i,cre);if(!a)return null;let c=hop(a[0],cre?i:i+V,cre);return c?[c[0],a[1]*c[1]]:null}
const add=(m,x,c)=>{let v=(m.get(x)||0)+c;if(v)m.set(x,v);else m.delete(x)};
function B(v,q,cre){let t=new Map;for(let [x,c] of v)for(let i=0;i<V;i++){let a=b(x,i,cre);if(a)add(t,a[0],a[1]*c*((pop(i&q)%2)?-1:1))}return t}
function D(v,shift=0){let t=new Map;for(let[x,c]of v)add(t,x,c*(pop((x&15)&(x>>>4))+shift));return t}
const eq=(a,b)=>a.size===b.size&&[...a].every(([x,c])=>b.get(x)===c);
const mult=(a,k)=>new Map([...a].filter(([x,c])=>c*k).map(([x,c])=>[x,c*k]));
function sum(a,b){let t=new Map(a);for(let[x,c]of b)add(t,x,c);return t}
let checked=0,comm=0;
for(let x=0;x<DIM;x++)for(let k=0;k<V;k++){let v=new Map([[x,1]]),N=pop(x),l=new Map;
for(let q=0;q<V;q++){
let A=w=>B(B(w,k,false),q,true),At=w=>B(B(w,q,false),k,true);
l=sum(l,sum(A(At(v)),At(A(v))));
let C=w=>{let t=new Map;for(let [y,c] of w){let s=0;for(let i=0;i<V;i++)s+=((pop(i&(k^q))%2)?-1:1)*(((y>>i)&1)+((y>>(i+V))&1));add(t,y,c*s)}return t};
let commut=sum(C(A(v)),mult(A(C(v)),-1));let rhs=mult(sum(B(B(v,k,false),k,true),mult(B(B(v,q,false),q,true),-1)),2);
if(!eq(commut,rhs))throw Error("comm");comm++}
let lowered=B(v,k,false),r=mult(sum(B(sum(mult(lowered,V-N+2),mult(D(lowered),2)),k,true),mult(D(v),V-N+2)),V);
if(!eq(l,r))throw Error("anticom");checked++}
return {anticomColumns:checked,commColumns:comm,allFock:true,includesEmptyFullUnbalanced:true}
}
console.log(JSON.stringify(controls()));
