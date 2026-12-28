function audit(){
const d=Array(12).fill(-750),k=Array(12).fill(-1),bins=Array(6).fill(0),min=Array(6).fill(Infinity),args=Array(6).fill(null),nmin=Array(6).fill(0),attempts=Array(6).fill(0),zeros={internal:0,final:0};let evals=0;
function sturm(x){evals++;let a=0n,b=1n,prev=1,count=0;for(let j=0;j<12;j++){let t=BigInt(d[j]-x)*b-1000000n*a;if(t){let s=t>0n?1:-1;if(s!==prev)count++;prev=s}else zeros[j===11?"final":"internal"]++;a=b;b=t}return count}
function eigen(i){let lo=-6000,hi=2000;if(sturm(lo)>=i||sturm(hi)<i)throw Error("bounds");while(hi-lo>1){let x=(hi+lo)>>1;if(sturm(x)<i)lo=x;else hi=x}return lo}
function process(n,c){bins[n]++;let x=eigen(1),y=eigen(2),v=128*(x+y)+1000*c;if(v<min[n]){min[n]=v;args[n]={k:k.slice(),x,y,c};nmin[n]=1}else if(v===min[n])nmin[n]++;if(v< -680320)throw Error("target")}
function assign(pos,n,spent,c){if(pos===n.length){process(n.length,c);return}let i=n[pos];for(let v=6;v<=15&&spent+v+6*(n.length-pos-1)<=32;v++){k[i]=v;d[i]=-125*(2*v+1);assign(pos+1,n,spent+v,c+v*(v+1));}k[i]=-1;d[i]=-750}
function combinations(start,left,p){if(!left){attempts[p.length]++;assign(0,p,0,0);return}for(let i=start;i<=12-left;i++)combinations(i+1,left-1,[...p,i]);}
for(let n=0;n<=5;n++)combinations(0,n,[]);
d.fill(0);let free=[eigen(1),eigen(2)],authorFree=[sturm(-1942),sturm(-1771)];
return{bins,min,args,nmin,attempts,evals,zeros,free,authorFree,count:bins.reduce((s,x)=>s+x,0)}}
return audit;