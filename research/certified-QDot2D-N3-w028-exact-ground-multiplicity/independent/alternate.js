function independent(){
const S=10n**135n,T=10n**15n;
const root=n=>{let l=0n,h=1n<<BigInt(Math.ceil(n.toString(2).length/2)+1);while(h-l>1n){let m=(h+l)>>1n;if(m*m<=n)l=m;else h=m}return l};
const floor=(a,b)=>a/b,ceil=(a,b)=>(a+b-1n)/b;
let lo=root(floor(450n*S*S,7n)),hi=lo+1n;if(!(7n*lo*lo<=450n*S*S&&7n*hi*hi>450n*S*S))throw Error("lambda");
let c0=floor(32n*S-hi,128n),c1=ceil(32n*S-lo,128n);if(c0<=0n)throw Error("c");
let rt0=root(c0*S),rt1=root(c1*S)+1n;
let off0=floor(3n*lo,8n),off1=ceil(3n*hi,8n);
let pole0=10n*rt0+off0,pole1=10n*rt1+off1;
let p0=floor(7n*(S+pole0),25n),p1=ceil(7n*(S+pole1),25n);
let ticks=(a,b)=>[String(floor(a*T,S)),String(ceil(b*T,S))],str=(a,b)=>[String(a),String(b)];
return {scale:String(S),lambda:str(lo,hi),c:str(c0,c1),offset:str(off0,off1),pole2:str(pole0,pole1),physical:str(p0,p1),poleTicks:ticks(pole0,pole1),physicalTicks:ticks(p0,p1)};
}

console.log(JSON.stringify(independent(),null,2));
