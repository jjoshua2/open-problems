function h1(h0q){
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},r17=new Int32Array(1<<17).fill(-1),p17=[],r18=new Int32Array(1<<18).fill(-1);for(let x=0;x<1<<18;x++){if(x<1<<17&&pc(x)===9){r17[x]=p17.length;p17.push(x)}if(pc(x)===9)r18[x]=0;}let rn=0;for(let x=0;x<1<<18;x++)if(r18[x]===0)r18[x]=rn++;const R=p17.length,N=18*R,ed=[];for(let x=0;x<6;x++)for(let y=0;y<3;y++){let i=3*x+y;ed.push([i,3*((x+1)%6)+y,x===5?-1:1]);if(y<2)ed.push([i,i+1,1])}
const maskp=new Int32Array(N+1),cols=[],vals=[],diag=new Int16Array(N);const slot=(h,i)=>i-(h<i?1:0),ins=(x,a,bit)=>((x&((1<<a)-1))|((x>>a)<<(a+1))|(bit<<a)),del=(x,a)=>((x&((1<<a)-1))|((x>>(a+1))<<a));
for(let h=0;h<18;h++){let moves=[];for(let [a,b,t] of ed){if(a===h||b===h){let j=a===h?b:a,src=slot(h,j),dst=slot(j,h),par=(Math.abs(j-h)-1)%2;moves.push({j,src,dst,w:-8*t*(par?-1:1)})}else{let z=(1<<slot(h,a))|(1<<slot(h,b));moves.push({z})}}for(let i=0;i<R;i++){let x=p17[i],k=h*R+i,d=0;for(let mv of moves){if(mv.z){let z=x&mv.z;if(z!==0&&z!==mv.z){d-=2;cols.push(h*R+r17[x^mv.z]);vals.push(2)}}else{let n=ins(del(x,mv.src),mv.dst,(x>>mv.src)&1);cols.push(mv.j*R+r17[n]);vals.push(mv.w)}}diag[k]=d;maskp[k+1]=cols.length}}
const C=Int32Array.from(cols),V=Int8Array.from(vals);const q0=h0q.map(Number),S=10n**12n,sub=Array.from({length:18},(_,j)=>(Math.floor(j/3)+j%3)%2===0).reduce((s,x,i)=>s|(Number(x)<<i),0),MAX=1e6;
const check=x=>{if(!Number.isSafeInteger(x))throw Error("integer")};
function rd(x,d){check(x);check(d);let a=Math.abs(x),k=Math.floor(a/d),r=a-k*d;if(r<0||r>=d)throw Error('round');return Math.sign(x)*(k+Number(2*r>=d))}
let apply=(w,absolute=false,shift=0)=>{let v=new Float64Array(N);for(let i=0;i<N;i++){let s=(shift-diag[i])*w[i];for(let j=maskp[i];j<maskp[i+1];j++)s+=(absolute?Math.abs(V[j]):-V[j])*w[C[j]];v[i]=s}return v};
const normalize=w=>{let m=0;for(let x of w){check(x);m=Math.max(m,Math.abs(x))}if(m>Number.MAX_SAFE_INTEGER/MAX||!m)throw Error('bound');for(let i=0;i<N;i++)w[i]=rd(w[i]*MAX,m);return w};
function cert(w,abs=false){let z=apply(w,abs),nm=0n,dn=0n,hi=0n,hd=1n;for(let i=0;i<N;i++){let x=BigInt(w[i]),y=BigInt(z[i]);nm-=x*y;dn+=8n*x*x;if(abs&&y*hd>hi*x){hi=y;hd=x}}return {upper12:String(nm*S/dn),num:String(nm),den:String(dn),...(abs?{lower12:String(-((hi*S+8n*hd-1n)/(8n*hd))),ratio:[String(hi),String(hd)]}:{})}}
let results=[];
for(let mode of ["edge-local","absolute"]){let w=new Float64Array(N);
for(let h=0;h<18;h++)for(let i=0;i<R;i++){let x=ins(p17[i],h,0),v=q0[r18[x]];if(mode==="absolute")w[h*R+i]=Math.max(1,rd(v,1e6));else if(h===(mode==="edge-local"?0:1))w[h*R+i]=rd(v,1e6)*(pc(x&sub)%2?-1:1)*(h%2?-1:1)}
w=normalize(w);let reps=mode==="absolute"?100:200;
for(let k=1;k<=reps;k++){w=normalize(apply(w,mode==="absolute",mode==="absolute"?0:32));if(mode==="absolute")for(let i=0;i<N;i++)if(!w[i])w[i]=1;if([50,100,200,400].includes(k))results.push({mode,k,...cert(w,mode==="absolute")})}
if(mode==="absolute"){let tmp=new Float64Array(N),touched=new Int32Array(4096),hi=0n,hd=1n,changes=0,maxTouch=0;
for(let i=0;i<N;i++){let nt=0;function add(j,z){if(tmp[j]===0){/* written zeros may duplicate; mark separately below */}tmp[j]+=z}
const di=-diag[i],outer=[[i,di]];for(let j=maskp[i];j<maskp[i+1];j++)outer.push([C[j],-V[j]]);
// positive/negative independent paths, mark support by nonzero sentinel array
let nz=new Set;for(let [j,a] of outer){if(!a)continue;let b=-diag[j];if(b){if(!nz.has(j)){nz.add(j);touched[nt++]=j;}add(j,a*b)}for(let k=maskp[j];k<maskp[j+1];k++){let l=C[k];if(!nz.has(l)){nz.add(l);touched[nt++]=l}add(l,-a*V[k])}}let s=0;for(let j=0;j<nt;j++){let k=touched[j];s+=Math.abs(tmp[k])*w[k];if(tmp[k]===0)changes++;tmp[k]=0}maxTouch=Math.max(maxTouch,nt);check(s);let n=BigInt(s),d=BigInt(w[i]);if(n*hd>hi*d){hi=n;hd=d}}
let target=hi*S*S,den=64n*hd;function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)/2n;if(y>=x)return x;x=y}}let b=isqrt(target/den);if(b*b*den<target)b++;results.push({mode:"signed-square",lower12:String(-b),ratio:[String(hi),String(hd)],maxTouch,changes});
}
}
return{N,R,edgeCount:ed.length,offdiag:C.length,results};
}
module.exports=h1;