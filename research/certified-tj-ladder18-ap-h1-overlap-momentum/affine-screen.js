function screen(){
 const pc=x=>{let n=0;while(x){x&=x-1;n++}return n},Nsite=12,edges=[];for(let x=0;x<6;x++)for(let y=0;y<2;y++)edges.push([2*x+y,2*((x+1)%6)+y,y?1:2,x===5?-1:1]);for(let x=0;x<6;x++)edges.push([2*x,2*x+1,2,1]);
 const make=h=>{let m=12-h,rank=new Int32Array(1<<m).fill(-1),spin=[];for(let x=0;x<1<<m;x++)if(pc(x)===6){rank[x]=spin.length;spin.push(x)}let Q=spin.length,N=h?12*Q:Q,cols=[],val=[],ptr=new Int32Array(N+1),diag=new Int16Array(N),center=new Int8Array(N);const slot=(hp,i)=>i-(hp>=0&&hp<i?1:0),ins=(x,a,bit)=>(x&((1<<a)-1))|((x>>a)<<(a+1))|(bit<<a),del=(x,a)=>(x&((1<<a)-1))|((x>>(a+1))<<a);
 for(let hh=0;hh<(h?12:1);hh++){let hole=h?hh:-1;for(let i=0;i<Q;i++){let k=hh*Q+i,x=spin[i];center[k]=h&&hole%2===1?1:0;for(let [a,b,w,twist] of edges){if(hole===a||hole===b){let j=hole===a?b:a,src=slot(hole,j),dst=slot(j,hole),v=ins(del(x,src),dst,x>>src&1),sign=(Math.abs(a-b)-1)%2?-1:1;cols.push(j*Q+rank[v]);val.push(-4*w*twist*sign)}else{let s=(1<<slot(hole,a))|(1<<slot(hole,b)),z=x&s;if(z&&z!==s){diag[k]-=w;cols.push(hh*Q+rank[x^s]);val.push(w)}}}ptr[k+1]=cols.length}}
 return {h,N,Q,rank,spin,cols:Int32Array.from(cols),val:Int8Array.from(val),ptr,diag,center}}
 const a0=make(0),a1=make(1),scale=1e8,rg=x=>Math.round(x),rd=(x,d)=>{if(!Number.isSafeInteger(x)||!Number.isSafeInteger(d)||d<=0)throw Error('integer');let a=Math.abs(x),k=Math.floor(a/d),r=a-k*d;if(r<0||r>=d)throw Error('remainder');return Math.sign(x)*(k+Number(2*r>=d))};
 // integer rounding scale 1e6 makes all partial weighted sums safe; 32I-H8 with delta4 multiplier in quarters.
 const S=10n**12n,ce=(a,b)=>a>=0n?(a+b-1n)/b:a/b,mx=1e6;
 function trial(a,delta4,steps,seed){let w=new Float64Array(a.N);for(let i=0;i<a.N;i++){if(a.h===0){let s=a.spin[i];let p=0;for(let j=0;j<12;j++)if(((Math.floor(j/2)+j%2)%2===0)&&(s>>j&1))p++;w[i]=p%2?-mx:mx}else{let jj=(i*7919+seed*104729)>>>0;w[i]=((jj^(jj>>>9))%997)-498}}
 let v=new Float64Array(a.N);for(let k=0;k<steps;k++){let m=0;for(let i=0;i<a.N;i++){let x=(48-a.diag[i]-2*delta4*a.center[i])*w[i];for(let j=a.ptr[i];j<a.ptr[i+1];j++)x-=a.val[j]*w[a.cols[j]];v[i]=x;m=Math.max(m,Math.abs(x))}if(!m||m*mx>Number.MAX_SAFE_INTEGER)throw Error('norm');for(let i=0;i<a.N;i++)v[i]=rd(v[i]*mx,m);[w,v]=[v,w]}
 let num=0n,den=0n,c=0n;for(let i=0;i<a.N;i++){let x=w[i],y=a.diag[i]*x;for(let j=a.ptr[i];j<a.ptr[i+1];j++)y+=a.val[j]*w[a.cols[j]];num+=BigInt(x)*BigInt(y);den+=BigInt(x)*BigInt(x);c+=BigInt(a.center[i])*BigInt(x)*BigInt(x)}return {delta4,steps,seed,N:a.N,num:String(num),den:String(8n*den),c:String(c),norm:String(den),energy12:String(ce(num*S,8n*den)),energy:Number(num)/Number(8n*den),center:Number(c)/Number(den),w:w.reduce((s,x)=>s+Number(x!==0),0)}
 }
 const z=trial(a0,0,300,0),rows=[];for(let d of [-12,-8,-6,-5,-4,-3,-2,0,2]){let r=trial(a1,d,450,1);let u0n=BigInt(z.num),u0d=BigInt(z.den),u1n=BigInt(r.num),u1d=BigInt(r.den),cn=BigInt(r.c),cd=BigInt(r.norm);
 // u0+u1 + c*(u1-u0)/(2-c) = [2u0(1-c)+2u1]/(2-c)
 let f=2n*(u0n*u1d*(cd-cn)+u1n*u0d*cd),g=u0d*u1d*(2n*cd-cn);rows.push({...r,bestCeiling12:String(ce(f*S,g)),bestCeiling:Number(f)/Number(g),f:String(f),g:String(g)});}
 return {edges,zero:z,one:rows,dim0:a0.N,dim1:a1.N,nnz0:a0.cols.length,nnz1:a1.cols.length};
}
module.exports=screen;