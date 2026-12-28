// Format-only validation. No execution or verification verdict.
export const LEGACY_FRAMEWORKS = Object.freeze(["flax", "torch", "jax", "julia", "c", "python", "mps"]);
export function legacyFramework(meta) {
 return Object.hasOwn(meta??{}, "state") && meta.state !== null && typeof meta.state === "object" &&
   Object.hasOwn(meta.state, "framework") && LEGACY_FRAMEWORKS.includes(meta.state.framework);
}
export function deterministicMetadata(meta) {
 const e=[], s=Object.hasOwn(meta??{}, "state") ? meta.state??{} : {}, d=Object.hasOwn(s,"deterministic") ? s.deterministic : null;
 if(!Object.hasOwn(s,"framework")||s.framework!=="deterministic") { if(d!=null)e.push("deterministic block on non-deterministic framework"); if(typeof meta.energy_per_site!=="number"||!Number.isFinite(meta.energy_per_site))e.push("legacy energy_per_site must be a finite number"); return e; }
 if(meta.sigma_method!=="deterministic"||meta.sigma_per_site!=null||meta.samples!=null)e.push("deterministic sigma_method required, no sigma/samples");
 for(const k of ["entry_point","build","kernel","adapter","checkpoint_url","checkpoint_sha256"])if(s[k]!=null)e.push("forbidden: "+k);
 if(!/^https:\/\/github\.com\/[A-Za-z0-9_.-]+\/[A-Za-z0-9_.-]+\/tree\/[0-9a-f]{40}(?:\/[A-Za-z0-9_.-]+)*$/.test(s.code_url??"")||String(s.code_url).split("/").some(x=>x==="."||x===".."))e.push("full commit and safe folder required");
 if(!s.licence)e.push("licence required");
 if(!d||typeof d!=="object")return [...e,"missing deterministic block"];
 if(d.kind!=="finite-variational")e.push("only finite-variational");
 if(!["node","python3"].includes(d.runtime))e.push("runtime not allowlisted");
 const ext=d.runtime==="node"?".mjs":".py";
 if(typeof d.script!=="string"||!d.script.endsWith(ext)||!d.script.split("/").every(x=>/^[A-Za-z0-9_][A-Za-z0-9_.-]*$/.test(x)))e.push("unsafe script path");
 if(typeof d.subspace!=="string"||d.subspace.trim().length<20)e.push("state finite subspace");
 if(!Number.isSafeInteger(d.dimension)||d.dimension<1)e.push("positive integer dimension required");
 if(!Number.isInteger(d.decimal_places)||d.decimal_places<0||d.decimal_places>15)e.push("invalid decimal_places");
 if(typeof meta.energy_per_site!=="string"||!isOnGrid(meta.energy_per_site,d.decimal_places))e.push("deterministic energy_per_site must be an exact decimal string on declared decimal grid");
 return e;
}
function frac(s) {
 if(typeof s!=="string"||s.length>90||!/^[-+]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][-+]?\d{1,3})?$/.test(s))throw Error("bad decimal");
 let [m,exp="0"]=s.toLowerCase().split("e"),neg=m.startsWith("-");m=m.replace(/^[-+]/,"");let [a,b=""]=m.split(".");
 let n=BigInt((a+b)||"0")*(neg?-1n:1n),k=Number(exp)-b.length;
 if(Math.abs(k)>100)throw Error("decimal exponent too large");
 return k>=0?[n*10n**BigInt(k),1n]:[n,10n**BigInt(-k)];
}
function isOnGrid(s,p){try{if(!Number.isInteger(p)||p<0||p>15)return false;const a=frac(s),n=Number(s);if(!Number.isFinite(n)||a[0]*10n**BigInt(p)%a[1]!==0n)return false;const b=frac(String(n));return a[0]*b[1]===b[0]*a[1];}catch{return false;}}
