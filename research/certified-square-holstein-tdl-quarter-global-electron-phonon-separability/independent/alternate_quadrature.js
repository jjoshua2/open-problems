function alt(){
const S=10n**30n,M=256n,assert=(b,m)=>{if(!b)throw Error(m)},ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b,floor=(a,b)=>-ceil(-a,b);
function at(k){let l=0n,h=0n;for(let j=0n;j<80n;j++){let d=(2n*j+1n)*k**(2n*j+1n),a=S/d,b=ceil(S,d);if(j%2n){l-=b;h-=a}else{l+=a;h+=b}}h+=ceil(S,161n*k**161n);return[l,h]}
let [a,b]=at(5n),[c,d]=at(239n),pl=16n*a-4n*d,ph=16n*b-4n*c;
function cosine(i){let k=2n*i+1n;k=k>M?2n*M-k:k;let l=pl*k/M,u=ceil(ph*k,M),xl=l*l/S,xu=ceil(u*u,S),t=[S,S],lo=S,hi=S;for(let j=1n;j<=30n;j++){let z=(2n*j)*(2n*j-1n);t=[t[0]*xl/(S*z),ceil(t[1]*xu,S*z)];if(j%2n){lo-=t[1];hi-=t[0]}else{lo+=t[0];hi+=t[1]}}lo-=ceil(t[1]*xu,S*61n*62n);return [lo,hi]}
let x=Array.from({length:Number(M)},(_,i)=>cosine(BigInt(i)));function root(n){if(n<2n)return n;let p=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let q=(p+n/p)/2n;if(q>=p){assert(p*p<=n&&(p+1n)**2n>n,'sqrt');return p}p=q}}
function quad(snum,sden,CI,CJ,muNum,muDen){let ss=S*S*snum/sden,shift=S*muNum/muDen,l=0n,h=0n,jl=0n,jh=0n;for(let a of x)for(let b of x){let e=-2n*(a[1]+b[1])-shift,f=-2n*(a[0]+b[0])-shift,p=e*e,q=f*f,m=e<=0n&&f>=0n?0n:(p<q?p:q),n=p>q?p:q,rl=root(m+ss),rh=root(n+ss)+1n;l+=rl;h+=rh;jl+=S*S/rh;jh+=ceil(S*S,rl)}
let EI=ceil(CI*ph*ph,3n*M*M*S),EJ=ceil(CJ*ph*ph,3n*M*M*S);return{I:[l/(M*M)-EI,ceil(h,M*M)+EI],J:[jl/(M*M)-EJ,ceil(jh,M*M)+EJ],mid:[l,h,jl,jh].map(String),err:[EI,EJ].map(String)}}
let H=quad(23n,20n,6n,9n,-42n,25n),Q=quad(1n,100n,42n,8200n,-36n,25n);
let str=z=>z.map(String),pack=z=>({I:str(z.I),J:str(z.J),mid:z.mid,err:z.err});
return{scale:String(S),pi:str([pl,ph]),quarter:pack(H),free:pack(Q)}
}