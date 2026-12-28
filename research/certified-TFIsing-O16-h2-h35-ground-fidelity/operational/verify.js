function evaluate(raw,prior){
 const qs=raw.map(x=>JSON.parse(x).q),N=[0n,0n],O={n:0n};
 const transforms=[];for(let swap of [false,true])for(let fx of [false,true])for(let fy of [false,true])transforms.push(Array.from({length:16},(_,i)=>{let x=i%4,y=i>>2;if(swap)[x,y]=[y,x];return 4*(fy?3-y:y)+(fx?3-x:x)}));
 const canon=new Uint16Array(65536),representatives=[],idx=new Map;
 for(let w=0;w<65536;w++){let mn=65536;for(let t of transforms){let m=0;for(let i=0;i<16;i++)if(w>>i&1)m|=1<<t[i];mn=Math.min(mn,m)}canon[w]=mn;if(mn===w){idx.set(w,representatives.length);representatives.push(w)}}
 if(representatives.length!==8548||qs.some(q=>q.length!==8548))throw Error('orbit count');
 const regions=[[0],[1],[5],[5,6,9,10],[0,1,4,5]],marg=regions.map(a=>[Array(1<<a.length).fill(0n),Array(1<<a.length).fill(0n)]),full=[[],[]],verifySingles=Array.from({length:16},()=>[0n,0n]);
 for(let w=0;w<65536;w++){let i=idx.get(canon[w]);let pop=0;for(let k=w;k;k&=k-1)pop++;let u=qs.map(q=>{let a=q[i];if(!Number.isSafeInteger(a)||((pop%2)?a!==0:a<=0))throw Error('q');return BigInt(a)});O.n+=u[0]*u[1];
 for(let j=0;j<2;j++){let a=u[j]*u[j];N[j]+=a;full[j].push(a);for(let k=0;k<16;k++)if(w>>k&1)verifySingles[k][j]+=a;for(let k=0;k<regions.length;k++){let r=regions[k].reduce((m,p,i)=>m+((w>>p&1)<<i),0);marg[k][j][r]+=a}}
 }
 if(N.some((n,i)=>n!==BigInt(prior.states[i].N))||O.n!==BigInt(prior.O))throw Error('prior norm/overlap');
 for(let i=0;i<16;i++){let a=i%4,b=i>>2,k=(a===0||a===3)+(b===0||b===3),j=[2,1,0][k];if(verifySingles[i].some((x,t)=>x!==marg[j][t][1]))throw Error('D4 type')}
 let S=10n**30n,T=10n**40n,Fscale=10n**15n,A=BigInt(prior.candidate[0]),B=BigInt(prior.candidate[1]),err=prior.states.reduce((z,x)=>z+BigInt(x.err),0n),ceil=(a,b)=>(a+b-1n)/b,delta=ceil(S*err,T);
 let root=n=>{let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(b-a>1n){let m=(a+b)>>1n;if(m*m<=n)a=m;else b=m}return a},dL=root((Fscale-B)*S*S/Fscale),dU=root((Fscale-A)*S*S/Fscale)+1n;
 const abs=x=>x<0n?-x:x,den=2n*N[0]*N[1],clip=a=>a<0n?0n:a>S?S:a,readout=(m,i)=>{if(m.some((a,j)=>a.reduce((s,x)=>s+x,0n)!==N[j]))throw Error('norm');let num=m[0].reduce((s,a,j)=>s+abs(a*N[1]-m[1][j]*N[0]),0n),tv=[clip(S*num/den-delta),clip(ceil(S*num,den)+delta)],p=[(S+tv[0])/2n,ceil(S+tv[1],2n)],fraction=[tv[0]*S/dU,clip(ceil(tv[1]*S,dL))];let favor=m[0].reduce((o,a,j)=>{let dif=a*N[1]-m[1][j]*N[0];o[dif<0n?'high':dif>0n?'low':'tie']++;if(dif<0n)o.highMask.push(j);return o},{high:0,low:0,tie:0,highMask:[]});return {favor,name:['corner1','edge1','center1','central4','corner4','full16'][i],num,den,tv,p,fraction,...(i!==5?{marginal:m}:{})}}
 let results=[...marg,full].map(readout);
 return {S,orbits:representatives.length,N,O:O.n,delta,quantumD:[dL,dU],quantumSuccess:[(S+dL)/2n,ceil(S+dU,2n)],results};
}
