function alternateCAR(){
const V=4, pc=n=>{let k=0;while(n){n&=n-1;k++}return k},add=(m,n,c)=>{let v=(m.get(n)||0)+c;if(v)m.set(n,v);else m.delete(n);}, lin=(...pairs)=>{let m=new Map;for(let [a,k] of pairs)for(let [n,c] of a)add(m,n,k*c);return m;};
function act(n,j,create){let b=1<<j;if(!!(n&b)===create)return null;return[n^b,1-2*(pc(n&(b-1))%2)]}
function B(v,p,create){let m=new Map;for(let [n,c] of v)for(let j=0;j<V;j++){// site-major, creation up after down; annihilation down after up
let a=act(n,2*j+(create?1:0),create);if(!a)continue;let b=act(a[0],2*j+(create?0:1),create);if(b)add(m,b[0],c*a[1]*b[1]*(1-2*(pc(p&j)%2)));}return m}
function diag(v,f){let m=new Map;for(let [n,c]of v)add(m,n,c*f(n));return m}
const D=n=>{let d=0;for(let j=0;j<4;j++)if((n&(3<<(2*j)))===(3<<(2*j)))d++;return d};
function C(n,q){let z=0;for(let j=0;j<4;j++)z+=pc((n>>(2*j))&3)*(1-2*(pc(j&q)%2));return z}
function equal(a,b){return a.size===b.size&&[...a].every(([n,c])=>b.get(n)===c)}
let ac=0,co=0,sectorCounts={};
for(let n=0;n<256;n++){let up=0,down=0;for(let j=0;j<4;j++){up+=(n>>(2*j))&1;down+=(n>>(2*j+1))&1}let k0=up+','+down;sectorCounts[k0]=(sectorCounts[k0]||0)+1;let v=new Map([[n,1]]);
for(let k=0;k<4;k++){let s=new Map;for(let p=0;p<4;p++){let A=w=>B(B(w,k,false),p,true),At=w=>B(B(w,p,false),k,true);s=lin([s,1],[A(At(v)),1],[At(A(v)),1]);let lhs=lin([diag(A(v),n=>C(n,p^k)),1],[A(diag(v,n=>C(n,p^k))),-1]),rhs=lin([B(B(v,k,false),k,true),2],[B(B(v,p,false),p,true),-2]);if(!equal(lhs,rhs))throw Error('comm');co++}
let c=4-up-down+2;let rhs=lin([B(diag(B(v,k,false),x=>c+2*D(x)),k,true),4],[diag(v,D),4*c]);if(!equal(s,rhs))throw Error('budget');ac++;
// scalar upper comparison using exact expectation of budget in this column; operator inequality follows diagonal bound on lowered
let nk=B(B(v,k,false),k,true).get(n)||0, ss=s.get(n)||0;
let bound=4*(4-Math.abs(up-down))*nk+4*Math.max(c,0)*Math.min(up,down);
if(ss>bound)throw Error('imbalance upper');
}}
return {ac,co,sectors:Object.keys(sectorCounts).length,sectorCounts};}
module.exports=alternateCAR;
