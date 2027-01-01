const p6=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const tr=[[20,0,0],[-20,0,0],[0,20,0],[0,0,-20],[10,10,0],[10,0,-10],[0,-10,10],[-10,-10,0]];
const sq=x=>x[0]*x[0]+x[1]*x[1]+x[2]*x[2];
const cent=x=>x.map(a=>a-20*Math.floor((a+10)/20));
const valid=(a,v)=>a.every((x,i)=>(x-v[i])%10===0)&&a.reduce((s,x,i)=>s+(x-v[i])/10,0)%2===0;
function direct(a){let d=1e9,m=0;for(let u=-2;u<=2;u++)for(let v=-2;v<=2;v++)for(let w=-2;w<=2;w++){if((u+v+w)%2!==0)continue;let z=(a[0]-10*u)**2+(a[1]-10*v)**2+(a[2]-10*w)**2;if(z<d){d=z;m=1;}else if(z===d)m++;} return [d,m];}
function repair(a){let c=cent(a),out=c,bd=sq(c);for(let keep=0;keep<3;keep++){let v=c.map((x,k)=>k===keep?x:x-(x<0?-10:10));let sd=sq(v);if(sd<bd){bd=sd;out=v;}}return out;}
function legacy(a){let c=cent(a),m=Math.min(...c.map(Math.abs));if(c.reduce((v,x)=>v+Math.abs(x),0)-m<=10)return c;return c.map(x=>Math.abs(x)>m?x-(x<0?-10:10):x);}
const r={points:0,signed_permutations:0,translations:0,nearest_multi:0,strict_inside:0,legacy_fail:0,legacy_spurious_inside:0,dist_checksum:0,fixed_controls:2};let extra={true_nearest_inside_nonunique:0,legacy_invalid_translation:0,legacy_distance_too_low:0,legacy_distance_too_high:0,max_nearest_multiplicity:0};const fail=(s,a)=>{throw Error(s+JSON.stringify(a))};
for(let x=-10;x<=10;x++)for(let y=-10;y<=10;y++)for(let z=-10;z<=10;z++){const a=[x,y,z], v=repair(a), old=legacy(a),d=sq(v),od=sq(old),[m,mults]=direct(a);if(d!==m||!valid(a,v))fail("base",a);r.points++;r.nearest_multi+=+(mults>1);r.strict_inside+=+(d<50);r.legacy_fail+=+(od!==d);r.legacy_spurious_inside+=+(od<50&&d>=50);r.dist_checksum+=d;extra.true_nearest_inside_nonunique+=+(mults>1&&d<50);extra.legacy_invalid_translation+=+!valid(a,old);extra.legacy_distance_too_low+=+(od<d);extra.legacy_distance_too_high+=+(od>d);extra.max_nearest_multiplicity=Math.max(extra.max_nearest_multiplicity,mults);
for(const p of p6)for(let k=0;k<8;k++){let b=p.map((h,i)=>a[h]*((k>>i)&1?-1:1));let vv=repair(b);if(sq(vv)!==d||!valid(b,vv))fail("sym",b);r.signed_permutations++;}
for(const v of tr){let b=a.map((x,i)=>x+v[i]), vv=repair(b);if(sq(vv)!==d||!valid(b,vv))fail("translation",b);r.translations++;}
}
if(sq(legacy([8,4,4]))!==36||sq(repair([8,4,4]))!==56||sq(legacy([6,6,6]))!==108||sq(repair([6,6,6]))!==68||extra.true_nearest_inside_nonunique!==0)throw Error("fixed controls");
const o=load("fcc_generic");const expected=JSON.parse(o["actual.jsonl"].trim().split("\n").at(-1)).matched; if(Object.keys(r).some(k=>r[k]!==expected[k]))throw Error(JSON.stringify([r,expected]));
store("fcc_generic_v8",{r,extra});text({verdict:"PASS",independent_oracle:"direct centered-independent lattice vectors 5^3 even parity, compare all three valid half-candidates + origin",r,extra})