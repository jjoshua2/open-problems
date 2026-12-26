function controlsAlt(){
let checks=0,m2=0,hi=0,same=0,amp2=0;for(let a=0;a<=20;a++)for(let b=1;a+b<=20;b++)for(let dir of [0,1]){let x=dir===0?a:b,y=dir===0?b:a;if(dir===1){x=b-1;y=a+1} // directed reverse of legal forward hop, starting (b-1,a+1) moves from second to first
let xp=x+1,yp=y-1;if(y<=0)throw Error('move');let dP=Number(xp===0)+Number(yp===0)-Number(x===0)-Number(y===0),m=x+y,expectedM2=m===2&&Math.abs(dP)===1;
let ksame=(x===0&&y===1)||(x>=1&&y>=2),cross2=(x===0&&y===2)||(x===1&&y===1),crossHi=(x===0&&y>=3)||(x>=2&&y===1);
if(Number(ksame)+Number(cross2)+Number(crossHi)!==1||ksame!==(dP===0)||cross2!==expectedM2)throw Error('partition');let amplitudeSquared=(x+1)*y;if(cross2&&amplitudeSquared!==2)throw Error('sqrt2');checks++;m2+=Number(cross2);hi+=Number(crossHi);same+=Number(ksame);amp2+=Number(cross2&&amplitudeSquared===2);
}
let occupancy=0;for(let n=0;n<=400;n++){let R=n>=2?(n-1)*(n-2)/2:0,P=n===0?1:0,ex=n>=2?n-1:0;if(n>=2&&n>2*ex)throw Error('c bound');if(n>=3&&n>3*R)throw Error('hi bound');if(n>=2&&n*(n-1)/2-ex!==R)throw Error('defect');occupancy++}
let geo=[];for(let L of [8,10,12,16,20]){let E=new Map;for(let i=0;i<L*L;i++){let x=i%L,y=Math.floor(i/L);for(let [dx,dy] of [[1,0],[-1,0],[0,1],[0,-1]]){let j=(x+dx+L)%L+L*((y+dy+L)%L),k=[Math.min(i,j),Math.max(i,j)].join(',');E.set(k,(E.get(k)||0)+1)}}if(E.size!==2*L*L||[...E.values()].some(x=>x!==2))throw Error('geometry');geo.push([L,E.size])}
let checksDP=[];for(let N of [4,6,8]){let dp=Array(N+1).fill(0n);dp[0]=1n; // rational example weights 2^p3^R, per-hole factor2, high factorial R; fixed N coefficient
for(let i=0;i<N;i++){let nx=Array(N+1).fill(0n);for(let n=0;n<=N;n++)for(let k=0;k+n<=N;k++){let w=n===0?2n:n<=2?1n:3n**BigInt((n-1)*(n-2)/2);nx[k+n]+=dp[k]*w}dp=nx}
checksDP.push({N,value:String(dp[N])});}
return {checks,m2,hi,same,amp2,occupancy,geo,checksDP};}