function verify(){
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(!b)throw Error("0");if(b<0n){a=-a;b=-b}let x=a<0n?-a:a,y=b;while(y){let z=x%y;x=y;y=z}return[a/x,b/x]},add=(a,b)=>q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]),pow=(a,n)=>n<0?pow(div(q(1),a),-n):q(a[0]**BigInt(n),a[1]**BigInt(n)),fac=n=>{if(n<0)throw Error("power");let v=1n;for(let j=2;j<=n;j++)v*=BigInt(j);return v},zero=q(0),sum=a=>a.reduce(add,zero),bin=(a,b)=>fac(a)/fac(b)/fac(a-b),moment=(p,a)=>div(q(fac(p)),pow(a,p+1)),pc=(a,b)=>{let c=Array.from({length:a.length+b.length-1},()=>zero);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=add(c[i+j],mul(a[i],b[j]));return c};
const R={1:{n:1,l:0,a:q(2),p:[q(1)]},20:{n:2,l:0,a:q(1),p:[q(1),q(-1)]},21:{n:2,l:1,a:q(1),p:[zero,q(1)]},30:{n:3,l:0,a:q(2,3),p:[q(3),q(-4),q(8,9)]},31:{n:3,l:1,a:q(2,3),p:[zero,q(4),q(-4,3)]},32:{n:3,l:2,a:q(2,3),p:[zero,zero,q(1)]}};
function radial(a,b){return {a:add(a.a,b.a),p:pc(a.p,b.p)}}
function norm(a,b){let x=radial(a,b);return sum(x.p.map((v,j)=>mul(v,moment(j+2,x.a))))}
function order(a,b,p,t){if(p<0||t<0)throw Error("negative"); // r>=s: integrate r=s+u using binomial
return sum(Array.from({length:p+1},(_,j)=>mul(q(bin(p,j)),mul(moment(p-j,a),moment(t+j,add(a,b))))))}
function kernel(l,m){if(m===2){if(l===0)return [[2,0,q(1)],[0,2,q(1)]];if(l===1)return[[1,1,q(-2,3)]];return []}
if(l===0)return [[1,0,q(1)],[-1,2,q(1,3)]];
return [[1-l,l,q(-1,(2*l-1)*(2*l+1))],[-1-l,l+2,q(1,(2*l+1)*(2*l+3))]]}
function oneHalf(a,b,l,m){let z=zero;for(let i=0;i<a.p.length;i++)for(let j=0;j<b.p.length;j++){if(!a.p[i][0]||!b.p[j][0])continue;for(let [u,v,c] of kernel(l,m))z=add(z,mul(mul(mul(a.p[i],b.p[j]),c),order(a.a,b.a,i+2+u,j+2+v)))}return z}
function both(a,b,l,m){return add(oneHalf(a,b,l,m),oneHalf(b,a,l,m))}

let a=R[1],orb=[R[20],R[30]],N0=norm(a,a),ss=[mul(N0,N0),...orb.map(x=>mul(q(2),mul(N0,norm(x,x))))],all=[a,...orb],str=x=>x.map(String).join("/"),res=[];
function raw(m){return all.map((x,i)=>all.map((y,j)=>{let D=both(radial(a,a),radial(x,y),0,m),E=both(radial(a,y),radial(x,a),0,m);return i===0&&j===0?D:i===0||j===0?mul(q(2),D):mul(q(2),add(D,E))}))}
for(let i=0;i<all.length;i++)for(let j=0;j<i;j++)if(norm(all[i],all[j])[0])throw Error('radial orthogonality');let J1=raw(1),J2=raw(2);
function matmul(A,B){return A.map(row=>B[0].map((_,j)=>sum(row.map((v,k)=>mul(v,B[k][j])))))}
function inverse(A){let n=A.length,M=A.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>q(i===j?1:0))]);for(let k=0;k<n;k++){let p=M[k][k];if(!p[0])throw Error("singular");M[k]=M[k].map(v=>div(v,p));for(let i=0;i<n;i++)if(i!==k){let c=M[i][k];M[i]=M[i].map((v,j)=>sub(v,mul(c,M[k][j])))}}return M.map(r=>r.slice(n))}
function squareRootUpper(incGround){let G=incGround?ss:ss.slice(1),M=incGround?J2:J2.slice(1).map(r=>r.slice(1)),A=M.map((r,i)=>r.map(v=>div(v,G[i]))),n=A.length;
if(sub(q(100),sum(A.map((r,i)=>r[i])))[0]<=0n)throw Error("initial trace");
let X=A.map((r,i)=>r.map((_,j)=>q(i===j?10:0)));for(let k=0;k<5;k++){let AX=matmul(A,inverse(X));X=X.map((r,i)=>r.map((v,j)=>div(add(v,AX[i][j]),q(2))))}
let B=X.map((r,i)=>r.map(v=>mul(G[i],v)));for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(sub(B[i][j],B[j][i])[0])throw Error("symmetry");
if(!incGround)B=[[q(1),zero,zero],[zero,...B[0]],[zero,...B[1]]];return B}
for(let mode of ['direct','direct-ground','tangent3','tangent3-ground','sqrt2','sqrt2-ground']){let J=mode.startsWith('direct')?J1:mode.startsWith('sqrt2')?squareRootUpper(mode.endsWith('ground')):J2.map((row,i)=>row.map((x,j)=>div(add(x,i===j?mul(q(9),ss[i]):zero),q(6))));let ground=mode.endsWith('ground'),K=J.slice(1).map((row,i)=>row.slice(1).map((x,j)=>ground?sub(x,div(mul(J[i+1][0],J[0][j+1]),J[0][0])):x));
const tail=q(-17,8),bare=[q(-5,2),q(-20,9)],den=10n**12n,fl=a=>{let z=a[0]*den;return z/a[1]-(z<0n&&z%a[1]?1n:0n)};
function test(t){if(sub(t,tail)[0]>0n)return false;let d=bare.map(b=>sub(t,b));if(d.some(x=>x[0]<=0n))throw Error("threshold");let A=K.map((row,i)=>row.map((v,j)=>sub(i===j?div(ss[i+1],d[i]):zero,v)));return A[0][0][0]>0n&&sub(mul(A[0][0],A[1][1]),mul(A[0][1],A[1][0]))[0]>0n}
let lo=-fl(neg(bare[1]))+1n,hi=fl(tail);if(!test(q(lo,den)))throw Error("start");while(hi-lo>1n){let mid=(lo+hi)/2n;if(test(q(mid,den)))lo=mid;else hi=mid}if(test(q(hi,den)))lo=hi;res.push({mode,J:J.map(row=>row.map(str)),K:K.map(row=>row.map(str)),ss:ss.map(str),floor:String(lo),next:test(q(lo+1n,den)),target:test(q(-2173857743160n,den))})}
return {raw1:J1.map(row=>row.map(str)),raw2:J2.map(row=>row.map(str)),results:res}}

console.log(JSON.stringify(verify(),null,2));
