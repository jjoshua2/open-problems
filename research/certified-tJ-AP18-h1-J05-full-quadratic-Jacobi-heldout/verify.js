function verifyH0(rows){
const pc=x=>{let p=0;while(x){x&=x-1;p++}return p},states=[],id=new Int32Array(1<<18).fill(-1),mask=(1<<18)-1,weights=[];
for(let x=0;x<=mask;x++)if(pc(x)===9){id[x]=states.length;states.push(x)}
let count=0;for(let [x,weight,size] of rows){let w=BigInt(weight),orb=new Set;if(w<=0n||id[x]<0)throw Error('input');
for(let shift=0;shift<6;shift++)for(let r of [-1,1])for(let f of [false,true])for(let flip of [false,true]){let y=0;for(let i=0;i<18;i++)if(x>>i&1){let a=Math.floor(i/3),b=i%3;y|=1<<(3*((r*a+shift+6)%6)+(f?2-b:b))}if(flip)y^=mask;orb.add(id[y])}
if(orb.size!==size||Math.min(...orb)!==id[x])throw Error('orbit');for(let i of orb){if(i<0||weights[i]!==undefined)throw Error('overlap');weights[i]=w;count++}}
if(count!==48620||states.length!==count)throw Error('complete');let edges=[];for(let i=0;i<18;i++)for(let j=i+1;j<18;j++){let x=Math.floor(i/3),y=Math.floor(j/3),a=i%3,b=j%3;if(x===y&&b-a===1||a===b&&[1,5].includes(y-x))edges.push((1<<i)|(1<<j))}
if(edges.length!==30)throw Error('edges');let num=0n,den=0n,hi=0n,hd=1n;for(let i=0;i<count;i++){let x=states[i],w=weights[i],s=0n;for(let e of edges){let z=x&e;if(z&&z!==e)s+=w+weights[id[x^e]];}num-=w*s;den+=4n*w*w;if(s*hd>hi*w){hi=s;hd=w}}
const S=10n**12n;return {N:count,orbits:rows.length,edges:edges.length,lower12:String(-((hi*S+4n*hd-1n)/(4n*hd))),upper12:String(num*S/den),num:String(num),den:String(den),weights:weights.map(String),ratio:[String(hi),String(hd)]};
}

function audit(h0q,prior){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},r17=new Int32Array(1<<17).fill(-1),p17=[],r18=new Int32Array(1<<18).fill(-1);for(let x=0;x<1<<18;x++){if(x<1<<17&&pc(x)===9){r17[x]=p17.length;p17.push(x)}if(pc(x)===9)r18[x]=0;}let rn=0;for(let x=0;x<1<<18;x++)if(r18[x]===0)r18[x]=rn++;const R=p17.length,N=18*R,ed=[];for(let x=0;x<6;x++)for(let y=0;y<3;y++){let i=3*x+y;ed.push([i,3*((x+1)%6)+y,x===5?-1:1]);if(y<2)ed.push([i,i+1,1])}
const maskp=new Int32Array(N+1),cols=[],vals=[],diag=new Int16Array(N);const slot=(h,i)=>i-(h<i?1:0),ins=(x,a,bit)=>((x&((1<<a)-1))|((x>>a)<<(a+1))|(bit<<a)),del=(x,a)=>((x&((1<<a)-1))|((x>>(a+1))<<a));
for(let h=0;h<18;h++){let moves=[];for(let [a,b,t] of ed){if(a===h||b===h){let j=a===h?b:a,src=slot(h,j),dst=slot(j,h),par=(Math.abs(j-h)-1)%2;moves.push({j,src,dst,w:-8*t*(par?-1:1)})}else{let z=(1<<slot(h,a))|(1<<slot(h,b));moves.push({z})}}for(let i=0;i<R;i++){let x=p17[i],k=h*R+i,d=0;for(let mv of moves){if(mv.z){let z=x&mv.z;if(z!==0&&z!==mv.z){d-=2;cols.push(h*R+r17[x^mv.z]);vals.push(2)}}else{let n=ins(del(x,mv.src),mv.dst,(x>>mv.src)&1);cols.push(mv.j*R+r17[n]);vals.push(mv.w)}}diag[k]=d;maskp[k+1]=cols.length}}
const C=Int32Array.from(cols),V=Int8Array.from(vals);const q0=h0q.map(Number),S=10n**12n,sub=Array.from({length:18},(_,j)=>(Math.floor(j/3)+j%3)%2===0).reduce((s,x,i)=>s|(Number(x)<<i),0),MAX=1e6;
const check=x=>{if(!Number.isSafeInteger(x))throw Error("integer")};
function rd(x,d){check(x);check(d);let a=Math.abs(x),k=Math.floor(a/d),r=a-k*d;if(r<0||r>=d)throw Error('round');return Math.sign(x)*(k+Number(2*r>=d))}
let apply=(w,absolute=false,shift=0)=>{let v=new Float64Array(N);for(let i=0;i<N;i++){let s=(shift-diag[i])*w[i];for(let j=maskp[i];j<maskp[i+1];j++)s+=(absolute?Math.abs(V[j]):-V[j])*w[C[j]];v[i]=s}return v};
const normalize=w=>{let m=0;for(let x of w){check(x);m=Math.max(m,Math.abs(x))}if(m>Number.MAX_SAFE_INTEGER/MAX||!m)throw Error('bound');for(let i=0;i<N;i++)w[i]=rd(w[i]*MAX,m);return w};
function cert(w,abs=false){let z=apply(w,abs),nm=0n,dn=0n,hi=0n,hd=1n;for(let i=0;i<N;i++){let x=BigInt(w[i]),y=BigInt(z[i]);nm-=x*y;dn+=8n*x*x;if(abs&&y*hd>hi*x){hi=y;hd=x}}return {upper12:String(nm*S/dn),num:String(nm),den:String(dn),...(abs?{lower12:String(-((hi*S+8n*hd-1n)/(8n*hd))),ratio:[String(hi),String(hd)]}:{})}}
let w=new Float64Array(N);
for(let i=0;i<R;i++){let x=ins(p17[i],0,0),v=q0[r18[x]];w[i]=rd(v,1e6)*(pc(x&sub)%2?-1:1)}
w=normalize(w);let checkpoints=[];for(let k=1;k<=200;k++){w=normalize(apply(w,false,32));if([50,100,200].includes(k))checkpoints.push({mode:'edge-local',k,...cert(w,false)})}
if(JSON.stringify(checkpoints)!==JSON.stringify(prior.results.slice(0,3)))throw Error('old seed exact mismatch');
let bound=0;for(let i=0;i<N;i++){let s=Math.abs(diag[i]);for(let j=maskp[i];j<maskp[i+1];j++)s+=Math.abs(V[j]);bound=Math.max(bound,s)}
function H(v){let mx=v.reduce((s,x)=>Math.max(s,Math.abs(x)),0);if(mx*bound>Number.MAX_SAFE_INTEGER)throw Error('H integer bound');return apply(v).map(x=>-x)}
let A=w,B=H(A),Cp=H(B),HC=H(Cp),den=new Int16Array(N),rr=new Float64Array(N),maxN=0,maxD=1;
for(let i=0;i<N;i++){den[i]=diag[i]+83;rr[i]=B[i]+83*A[i];if(den[i]<=0||!Number.isSafeInteger(rr[i]))throw Error('Jacobi');if(Math.abs(rr[i])*maxD>maxN*den[i]){maxN=Math.abs(rr[i]);maxD=den[i]}}
if(!maxN)throw Error('zero residual');let Dp=new Float64Array(N);for(let i=0;i<N;i++){let a=BigInt(Math.abs(rr[i]))*1000000n*BigInt(maxD),b=BigInt(den[i])*BigInt(maxN),n=a/b,r=a%b;Dp[i]=Math.sign(rr[i])*Number(n+(2n*r>=b?1n:0n))}
let HD=H(Dp);
function dot(a,b){let s=0n;for(let i=0;i<N;i++)s+=BigInt(a[i])*BigInt(b[i]);return s}
function det(m){if(m.length===1)return m[0][0];if(m.length===2)return m[0][0]*m[1][1]-m[0][1]*m[1][0];return m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0])}
const minors=m=>[1,2,3].map(k=>det(m.slice(0,k).map(r=>r.slice(0,k)))),pd=m=>minors(m).every(x=>x>0n);
function span(v,h){let G=v.map(a=>v.map(b=>dot(a,b))),K=v.map(a=>h.map(b=>dot(a,b)));if(!pd(G)||K.some((r,i)=>r.some((x,j)=>x!==K[j][i])))throw Error('Gram or H');let mat=t=>K.map((r,i)=>r.map((x,j)=>x*S-8n*t*G[i][j]));let l=-20000000000000n,u=BigInt(checkpoints[2].upper12);if(!pd(mat(l))||pd(mat(u)))throw Error('bracket');while(u-l>1n){let m=(l+u)>>1n;if(pd(mat(m)))l=m;else u=m}return {G,K,gramMinors:minors(G),ticks:[l,u],lowMinors:minors(mat(l)),upperMinors:minors(mat(u))}}
let raw=span([A,B,Cp],[B,Cp,HC]),jacobi=span([A,B,Dp],[B,Cp,HD]),oldLower=BigInt(checkpoints[2].num)*S/BigInt(checkpoints[2].den)-1n,gain=oldLower-raw.ticks[1],matched=jacobi.ticks[0]-raw.ticks[1];
if(N!==437580||C.length!==7636200)throw Error('census');
return JSON.parse(JSON.stringify({N,R,edgeCount:ed.length,offdiag:C.length,bound,checkpoints,maxN,maxD,denRange:[den.reduce((a,b)=>Math.min(a,b)),den.reduce((a,b)=>Math.max(a,b))],maxAbs:[A,B,Cp,HC,Dp,HD].map(v=>v.reduce((s,x)=>Math.max(s,Math.abs(x)),0)),raw,jacobi,oldLower,gain,matched,primary:gain>=376796343n,matchedPass:matched>=50000000n,stretch:raw.ticks[1]<=-10407470000000n},(_,x)=>typeof x==='bigint'?String(x):x))}
if(typeof module!=='undefined'&&require.main===module){let fs=require('fs'),read=f=>JSON.parse(fs.readFileSync(f));console.log(JSON.stringify(audit(verifyH0(read('h0-compressed.json')).weights,read('h1-output.json')),null,2))}
