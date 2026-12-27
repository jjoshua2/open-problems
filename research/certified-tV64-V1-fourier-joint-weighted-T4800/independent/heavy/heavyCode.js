
function heavyPSD(s,wit){
 let b=s.block(wit.n,wit.chars),n=b.rep.length;if(JSON.stringify(b.rep)!==JSON.stringify(wit.rep)||JSON.stringify(b.sizes)!==JSON.stringify(wit.sizes))throw Error("orbit mismatch");
 let R=BigInt(wit.scale)**2n,F=1048576,FS=BigInt(F)**2n,vec=wit.vec.map(v=>v.map((x,i)=>BigInt(x)*BigInt(b.sizes[i]))),T=(i,j)=>{let z=BigInt(b.H[i].get(j)||0)-(i===j?BigInt(wit.cut)*BigInt(b.sizes[i]):0n);z*=R;for(let q of vec)z+=q[i]*q[j];return z};
 let A=Array.from({length:n},(_,i)=>Float64Array.from({length:i+1},(_,j)=>Number(T(n-1-i,n-1-j))/Number(R)-(i===j?10:0)));
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],v=a[j],k=0;for(;k+3<j;k+=4)v-=a[k]*c[k]+a[k+1]*c[k+1]+a[k+2]*c[k+2]+a[k+3]*c[k+3];for(;k<j;k++)v-=a[k]*c[k];if(i===j){if(!(v>0))throw Error("proposal fail");a[j]=Math.sqrt(v)}else a[j]=v/c[j]}}
 // Independently proposed reverse order integer factor. Pair-dependent strictly integer bound.
 let norms=[],maxZ=0;for(let i=0;i<n;i++){let norm=0n;for(let j=0;j<=i;j++){let z=Math.round(A[i][j]*F);if(!Number.isSafeInteger(z))throw Error("factor int");A[i][j]=z;maxZ=Math.max(maxZ,Math.abs(z));norm+=BigInt(z)**2n}norms.push(norm)}
 // Balanced two-lane dot, no under/overflow: terms integral, intermediates integral; absolute error gamma_(ceil(k/2)+2) times Cauchy <= (norm_i+norm_j)/2.
 let margins=Array(n).fill(0n),entries=0,maxErr=0n;
 for(let i=0;i<n;i++){let a=A[i];for(let j=0;j<=i;j++){let c=A[j],x=0,y=0,k=0;for(;k+1<=j;k+=2){x+=a[k]*c[k];y+=a[k+1]*c[k+1]}if(k<=j)x+=a[k]*c[k];let approx=x+y;if(!Number.isInteger(approx)||!Number.isFinite(approx))throw Error("dot");
 let op=BigInt(Math.ceil((j+1)/2)+2),den=2n*((1n<<53n)-op),err=(op*(norms[i]+norms[j])+den-1n)/den;if(err>maxErr)maxErr=err;
 let v=T(n-1-i,n-1-j)*FS-R*BigInt(approx),e=R*err;entries++;if(i===j)margins[i]+=v-e;else{let abs=(v<0n?-v:v)+e;margins[i]-=abs;margins[j]-=abs}
 }}
 let min=margins.reduce((a,b)=>a<b?a:b);return {i:wit.i,n,entries,commutationChecks:s.checked,rank:vec.length,cut:wit.cut,maxZ,maxErr:String(maxErr),marginNum:String(min),marginDen:String(R*FS),marginApprox:Number(min)/Number(R*FS),pass:min>0n,method:"reverse factor, pairwise two-lane directed error with pair exact row norms"}
}