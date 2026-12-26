function controls(){
const S=16n,g=1000n,err=8n,p0=25n,p1=17n; // all values share an arbitrary unit
let cells=[];for(let k=0n;k<S;k++){let l=k,u=k+1n,pmin=(p0*S+(p1-p0)*u),m=(2n*l-S)**2n<(2n*u-S)**2n?(2n*l-S)**2n:(2n*u-S)**2n,delta=err*m,base=pmin*S; // p and delta scaled S²
let reserve=2n*base*delta+delta*delta;for(let v=l*32n;v<=u*32n;v++){let full=32n*S,p=(p0*full+(p1-p0)*v)*full,s=err*(2n*v-full)**2n,actual=2n*p*s+s*s;if(actual*S**4n<reserve*full**4n)throw Error('slack')}
cells.push({k:String(k),bonus:String(reserve)})}
if(cells[7].bonus!=="0"||cells[8].bonus!=="0")throw Error('midpoint');
let select=(s,t,w)=>{let a=s<t-w?s:t-w;return a>0n?a:0n};if(select(3n,0n,1n)!==0n||select(0n,5n,1n)!==0n||select(3n,10n,4n)!==3n)throw Error('reserve cap');
return{cells,midpointZero:true,tailNonwin:true,slackNonwin:true,independentCaps:true}
}