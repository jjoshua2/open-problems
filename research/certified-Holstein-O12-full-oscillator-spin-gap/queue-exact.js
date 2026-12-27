
function rowContext(b,c,o,E,zM,delta=0){
 const S1=1000000,EE=Number(E/1000000n);if(E%1000000n!==0n)throw Error("grid");
 let K=c.K,Dg=[0,1].map(D=>{let cut=Number(cd(BigInt(zM)*(BigInt(4+2*D)*S+10000000n),S*1000000n));return c.ranks.map(r=>r*S1-EE-(r===c.M?cut:0)-delta)});
 let ad=o.adj.map(a=>a.map(({j,sh,ref})=>({off:j*K,perm:o.perms[sh+1][+ref]}))),gs=o.er.map(i=>Array.from(c.g.slice(i*6,i*6+6))),dg=o.er.map(i=>Dg[b.D[i]]),N=o.er.length*K;
 function sumOff(q,e,k){let off=e*K,a=ad[e],g=gs[e],v=0;for(let x of a)v+=S1*q[x.off+x.perm[k]];let ptr=k*6,cs=c.counts[k];for(let j=0;j<6;j++){let up=c.raise[ptr+j],dn=c.lower[ptr+j],w=g[j];if(w)v+=w*((up>=0?q[off+up]:0)+(dn>=0?cs[j]*q[off+dn]:0))}if(!Number.isSafeInteger(v))throw Error("off integer guard");return v}
 return{K,N,ad,gs,dg,sumOff}
}
function queueRepair(b,c,o,E,zM,maxPop=5000000,scale=10,delta=1000,changes=[]){
 let ctx=rowContext(b,c,o,E,zM,delta),{K,N,ad,gs,dg,sumOff}=ctx,q=new Int32Array(N),flag=new Uint8Array(N),queue=new Uint32Array(N+1);let head=0,tail=0,active=0;
 for(let e=0;e<o.er.length;e++)for(let k=0;k<K;k++){q[e*K+k]=o.q[o.rel[e]][k]*scale;if(q[e*K+k]<=0)throw Error("q init")}for(let [i,v]of changes)q[i]+=v;
 const push=i=>{if(!flag[i]){flag[i]=1;queue[tail]=i;tail=(tail+1)%(N+1);active++;if(active>N)throw Error("queue")}};
 let first=0;for(let e=0;e<o.er.length;e++)for(let k=0;k<K;k++){let i=e*K+k,d=dg[e][k]*q[i];if(!Number.isSafeInteger(d))throw Error("diag guard");if(d<sumOff(q,e,k)){push(i);first++}}
 notify({first,N});let pop=0,updates=0,maxQ=0,maxAdd=0;for(;active&&pop<maxPop;pop++){let i=queue[head];head=(head+1)%(N+1);active--;flag[i]=0;let e=Math.floor(i/K),k=i-e*K,diag=dg[e][k],off=sumOff(q,e,k),d=diag*q[i];if(!Number.isSafeInteger(d)||diag<=0)throw Error("diag guard");if(d<off){let target=Math.ceil(off/diag);if(target*diag<off)target++;let add=Math.max(1,target-q[i]);let v=q[i]+Math.ceil(1.3*add);if(v>=2**31||!Number.isSafeInteger(v))throw Error("q growth");q[i]=v;maxQ=Math.max(maxQ,v);maxAdd=Math.max(maxAdd,add);updates++;
 for(let a of ad[e])push(a.off+a.perm[k]);for(let j=0;j<6;j++)if(gs[e][j]){let up=c.raise[k*6+j],dn=c.lower[k*6+j];if(up>=0)push(e*K+up);if(dn>=0)push(e*K+dn)}}
 if(pop%1000000===999999)notify({pop:pop+1,active,updates,maxAdd,maxQ})}
 return{q,pop,active,updates,first,maxAdd,maxQ,pass:active===0}
}
function exactO12Grid(b,c,o,E,zM,q){let {K,N,dg,sumOff}=rowContext(b,c,o,E,zM),min=null,minRatio=Infinity,minAt=-1,minRatioAt=-1,bad=0,zero=0,qMin=Infinity,qMax=0;for(let e=0;e<o.er.length;e++)for(let k=0;k<K;k++){let i=e*K+k,d=dg[e][k]*q[i],off=sumOff(q,e,k),v=d-off;if(!Number.isSafeInteger(d)||!Number.isSafeInteger(v)||q[i]<=0)throw Error("exact guard");if(v<0)bad++;if(v===0)zero++;if(min===null||v<min){min=v;minAt=i}if(v/q[i]<minRatio){minRatio=v/q[i];minRatioAt=i}qMin=Math.min(qMin,q[i]);qMax=Math.max(qMax,q[i])}
 return {E:String(E),zM:String(zM),rows:N,expanded:2*N,bad,zero,pass:bad===0&&zero===0,min:String(min),minAt,minRatio,minRatioAt,qMin,qMax,den:"1000000"}
}
