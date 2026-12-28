function census(D=5){
const hole=[],part=[];for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){let k=x*x+y*y+z*z;if(k<=2)hole.push([2-k,-x,-y,-z]);else if(k<=2+D)part.push([k-2,x,y,z]);}
function dp(modes){let m=Array.from({length:D+1},()=>Array.from({length:D+1},()=>new Map));m[0][0].set("0,0,0",1n);
for(let [c,x,y,z]of modes)for(let h=D;h>=1;h--)for(let d=D;d>=c;d--)for(let[k,n]of m[h-1][d-c]){let p=k.split(',').map(Number),t=[p[0]+x,p[1]+y,p[2]+z].join(',');m[h][d].set(t,(m[h][d].get(t)||0n)+n);}return m;}
let H=dp(hole),P=dp(part),one=Array.from({length:D+1},()=>new Map);
function conv(a,b,c){for(let[k,n]of a){let p=k.split(',').map(Number);for(let[l,m]of b){let q=l.split(',').map(Number),t=[p[0]+q[0],p[1]+q[1],p[2]+q[2]].join(',');c.set(t,(c.get(t)||0n)+n*m);}}}
for(let h=0;h<=D;h++)for(let i=0;i<=D;i++)for(let j=0;j+i<=D;j++)conv(H[h][i],P[h][j],one[i+j]);
let two=Array.from({length:D+1},()=>new Map);for(let i=0;i<=D;i++)for(let j=0;j+i<=D;j++)conv(one[i],one[j],two[i+j]);
const sum=m=>String([...m.values()].reduce((s,n)=>s+n,0n)),star=k=>k.split(',').map(Number).map(Math.abs).sort((a,b)=>b-a).join(','),k2=k=>k.split(',').map(Number).reduce((s,x)=>s+x*x,0);
let all=new Map;for(let d=0;d<=D;d++)for(let[k,n]of two[d])if(!all.has(k))all.set(k,d);
const stars=new Map;for(let[k,d]of all){let s=star(k),a=stars.get(s)||{d,n:0};if(a.d!==d)throw Error('sym');a.n++;stars.set(s,a);}
return {D,hole:hole.length,part:part.length,one:one.map(m=>({n:m.size,count:sum(m)})),two:two.map(m=>({n:m.size,count:sum(m),maxK2:Math.max(...[...m.keys()].map(k2))})),all:all.size,stars:stars.size,maxK2:Math.max(...[...all.keys()].map(k2)),starRows:[...stars].sort((a,b)=>k2(a[0])-k2(b[0])),support:[...all].sort()};
}
function scalar(census){
const D=10n**45n,T=10n**12n,ceil=(a,b)=>(a+b-1n)/b;
let pl=0n,pu=0n;for(let x of [2n,3n]){for(let j=0n;j<=100n;j++){let den=(2n*j+1n)*x**(2n*j+1n);if(j%2n===0n){pl+=D/den;pu+=ceil(D,den);}else{pl-=ceil(D,den);pu-=D/den;}}pl-=ceil(D,203n*x**203n);}pl*=4n;pu*=4n;function root(n){let l=0n,h=1n;while(h**3n<=n)h*=2n;while(h-l>1n){let m=(h+l)/2n;if(m**3n<=n)l=m;else h=m;}return l;}
let aL=root(36n*pl**4n/(38n**2n*D)),aU=root(ceil(36n*pu**4n,38n**2n*D))+1n,b=34559784n*10n**6n,U=122348651205874n;
let floor=k=>(BigInt(k)*aL*T/D)+b,up=k=>ceil(BigInt(k)*aU*T,D)+b;
if(!(up(65)<U&&floor(66)>U))throw Error("cap");
let rows=census.support.map(([k,d])=>[k,d,String(floor(60+d))]);
let a=[0,0],max=[0,0],bball=[0,0];for(let [k,d]of census.support){let p=k.split(',').map(Number),k2=p.reduce((s,x)=>s+x*x,0),s=k2%2;if(d%2!==s)throw Error('parity');a[s]++;max[s]=Math.max(max[s],k2);}
const pts=census.support.map(([k])=>k.split(',').map(Number)),axis=Math.max(...pts.map(p=>p[0])),face=Math.max(...pts.map(p=>p[0]+p[1])),body=Math.max(...pts.map(p=>p[0]+p[1]+p[2]));let hull=0,hmax=0,ball=0;for(let x=-15;x<=15;x++)for(let y=-15;y<=15;y++)for(let z=-15;z<=15;z++){let k=x*x+y*y+z*z,p=k%2;if(k<=225)ball++;if(k<=(p?225:144))bball[p]++;let t=[Math.abs(x),Math.abs(y),Math.abs(z)].sort((a,b)=>b-a);if(t[0]<=axis&&t[0]+t[1]<=face&&t.reduce((s,x)=>s+x,0)<=body){hull++;hmax=Math.max(hmax,k);}}
const lw=898334805074170n; // 1e15 coefficient from prior direct LW; use .9 main control fallback
let lwFloor=k=>2n*BigInt(k)*aL*T/D-ceil(lw*76n*T,10n**15n),lwCap=0;while(lwFloor(lwCap+1)<=U)lwCap++;
let oldLWplain=k=>2n*BigInt(k)*aL*T/D-684n*T/10n,lwPlain=0;while(oldLWplain(lwPlain+1)<=U)lwPlain++;
return {pi:[String(pl),String(pu)],aInterval:[String(aL),String(aU)],b:String(b),U:String(U),Kcap:65,K65Upper:String(up(65)),K66Lower:String(floor(66)),evenExcludedGap:String(floor(66)-U),oddExcludedGap:String(floor(67)-U),a,max,bball,ball,axis,face,body,hull,hmax,lwCap,lwPlain,material:max[0]*4<=144*3&&max[1]*4<=225*3,rows};}
const c=census();console.log(JSON.stringify({census:c,scalar:scalar(c)},null,2));