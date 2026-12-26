function extras(){
const Q=10n**18n, floor=(a,b)=>a/b,ceil=(a,b)=>(a+b-1n)/b;
function arc(p){let lo=0n,hi=0n;for(let k=0n;k<30n;k++){let d=(2n*k+1n)*p**(2n*k+1n),a=floor(Q,d),b=ceil(Q,d);if(k%2n===0n){lo+=a;hi+=b;}else{lo-=b;hi-=a;}}hi+=ceil(Q,61n*p**61n);return [lo,hi]}
// wider scale for Machin, use cruder rational pi bounds independently enough for K:
let [a,b]=arc(5n),[c,d]=arc(239n);let L=16n*a-4n*d,U=16n*b-4n*c;if(L<3141592653589792800n||U>3141592653589793600n)throw Error('pi'); // conservative verified
let kinetic=[];for(let [N,open,k] of [[32n,false,1276n],[32n,true,1252n],[504n,false,1274n]]){
let divisor=open?2n*(N+1n):N,xL=L/divisor,xU=ceil(U,divisor),sin=xL-ceil(xU**3n,6n*Q**2n);if(sin<=0n)throw Error('sin');let num=open?2n*(Q-sin):4n*Q,den=N*sin;if(1000n*num>k*den)throw Error('kinetic');kinetic.push({N:String(N),open,numerator:String(num),denominator:String(den),cap:String(k)});
}
let ln4=0n;for(let i=0n;i<30n;i++){let d=(2n*i+1n)*3n**(2n*i+1n);ln4+=ceil(4n*Q,d)}ln4+=ceil(4n*Q*9n,8n*61n*3n**61n);if(ln4>1387n*Q/1000n)throw Error('ln4');
let log=[];for(let x=1n;x<=3n;x++){let E=Q,t=Q;for(let j=1n;j<=30n;j++){t=t*x/j;E+=t}let y=ceil(Q*Q,E),power=Q,sum=0n;for(let j=1n;j<=40n;j++){power=ceil(power*y,Q);sum+=ceil(power,j)}power=ceil(power*y,Q);sum+=ceil(power*Q,41n*(Q-y));if(sum>[459n,146n,52n][Number(x-1n)]*Q/1000n)throw Error('log');log.push({x:String(x),upper:String(sum)});}
return {pi:[String(L),String(U)],kinetic,ln4:String(ln4),log};
}