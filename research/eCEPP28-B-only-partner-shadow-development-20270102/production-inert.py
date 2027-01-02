#!/usr/bin/env python3
"""eCEPP28 B independent 256-bit Laplace-Wick and displaced H upper, CPP nonpositive order only. Hard disabled."""
import argparse,csv,hashlib,io,json,os,re,resource,shutil,stat,sys,time,math,struct,copy
from itertools import product,combinations
from pathlib import Path
from decimal import Decimal
from fractions import Fraction as F
CLAIM='d1e26a00c625422baa43d71edf0d74f419465311';CG='c5e37d5481cf4b126b8f7e3993410f8f89c74c6d';CS='5d92541e7acb31a66cf1dba102af5e0f95008f4d9e952bd99c49b324da82c6dd';AUD='56b3c6ce4240733bb6f7fed7ff5b1ddd9fda628a0577ddb100ca39fc824d1878'
LO='e62e795968c0c28c730a4c78d1324512d4bb8c86';UP='cbe5e9d31b0d2f0a95396095e96d489dfbf47b3a';RG='205e4f47964f390648b219da118705504f92b896'
MAN='78679bb9cd9fb0a67ecd3088cf56a27c1a64b4017d636a4da99e2e03d7cccb98'
PINS={"B-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","BINDING-REVIEW.md":"d1fc6fcd7daa8421f6c0674ecd87dbec121ab67602930f4cda2eecc87c7b3cc4","BINDING.md":"2864b6aea12a0db4de8f557f71c238947523aa8dd027295aaedb326c1fceab3f","B_cpp.casino":"90106e6d1c537d68f2160582e5043716d481ba47710a5e07e85ab5ef7fe3124a","B_cpp.molpro":"83054bc9d3d2feae7fd55f4908cf5a04b70ba4ea87b41217f61a6b55601e3374","Be-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","Be_cpp.casino":"14c5d8840b00f8b915954833e09fad7ad060ae6e3b59aed1aa410a595aab5577","Be_cpp.molpro":"9a3c0d9b972ede93a3ddb98343be443294e38f470950abaa320ed5deb23041eb","C-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","CLAIM.md":"5d92541e7acb31a66cf1dba102af5e0f95008f4d9e952bd99c49b324da82c6dd","CONTROLS.json":"cb9eb244f0f72ae281540ff5efda640fd2b498d98c92fd5fa0b819a0314dfdb1","CURRENT-LOWER.csv":"5acffc68cacad2473d279604d0adf77eb469b8caa732a7dcb2414e1d0866ac61","CURRENT-UPPER.md":"8cc328007574d1490812b38d32dd653b9e402f045e9622a8ed2600bab228f252","C_cpp.casino":"d25fdc8c38ba51500d27e69a58231b94c19870d333793d7721000e5bfacc5464","C_cpp.molpro":"fa581627fe8d9265a0412d064669f2ea52fff85352aab14595e1d476921476db","DESIGN.md":"f18bea5729c9180ed56de3ad2a3fb4ace60d1852425365f69287d3d75d093430","F-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","FIXTURE-ARMOR.json":"1965f47bcc4c6cd8f0600fef4781ca94c6057722f118992270223182de7d0c1d","FIXTURE-MANIFEST.sha256":"b8e18fc31489b067ad55fe54d19ece4952f98d76d712d8ce99079e0ba317f2f9","FIXTURE-X-AUTHOR-main.txt":"b3c018c3abc4e2b8398796a1fa86b10a41b271918ee4d599b287e1582b82c32a","FIXTURE-X-AUTHOR-pin.txt":"b3c018c3abc4e2b8398796a1fa86b10a41b271918ee4d599b287e1582b82c32a","FIXTURE-X-CPP-CASINO-main.dat":"57379eb180bf1be288e562b230ebd7f8416e3f1f6c5db402e09115ecf95c9136","FIXTURE-X-CPP-CASINO-pin.dat":"57379eb180bf1be288e562b230ebd7f8416e3f1f6c5db402e09115ecf95c9136","FIXTURE-X-CPP-MOLPRO-main.dat":"0b7da5b3333011525390cc7bf1afd72c2de74c72cac517c79b3f39d9d4f1092b","FIXTURE-X-CPP-MOLPRO-pin.dat":"0b7da5b3333011525390cc7bf1afd72c2de74c72cac517c79b3f39d9d4f1092b","FIXTURE-X-CPP-main.json":"b3463508b8e8676c83984592434a7eb0ef5501b253d1c0d7e2fffda0b2f23403","FIXTURE-X-CPP-pin.json":"b3463508b8e8676c83984592434a7eb0ef5501b253d1c0d7e2fffda0b2f23403","FIXTURE-X-PP-main.dat":"91379510de5bd883e055371fe3ce504b8ccb66f6c636bb88f99d5330aa6f6f37","FIXTURE-X-PP-pin.dat":"91379510de5bd883e055371fe3ce504b8ccb66f6c636bb88f99d5330aa6f6f37","FIXTURE-X-noCPP-main.json":"6b3727d04d590052cbf3e7231d806b747aac2848d5f3d3adfc8af669f07212ad","FIXTURE-X-noCPP-pin.json":"6b3727d04d590052cbf3e7231d806b747aac2848d5f3d3adfc8af669f07212ad","FIXTURE-Y-AUTHOR-main.txt":"b3c018c3abc4e2b8398796a1fa86b10a41b271918ee4d599b287e1582b82c32a","FIXTURE-Y-AUTHOR-pin.txt":"b3c018c3abc4e2b8398796a1fa86b10a41b271918ee4d599b287e1582b82c32a","FIXTURE-Y-CPP-CASINO-main.dat":"57379eb180bf1be288e562b230ebd7f8416e3f1f6c5db402e09115ecf95c9136","FIXTURE-Y-CPP-CASINO-pin.dat":"57379eb180bf1be288e562b230ebd7f8416e3f1f6c5db402e09115ecf95c9136","FIXTURE-Y-CPP-MOLPRO-main.dat":"13f04cbd554f50f690a17bf45123640c4feeb9ab4153e452e6d78fb95d62bb3d","FIXTURE-Y-CPP-MOLPRO-pin.dat":"13f04cbd554f50f690a17bf45123640c4feeb9ab4153e452e6d78fb95d62bb3d","FIXTURE-Y-CPP-main.json":"f7d65ed72c3dda02f976aeaa8533e16e8a65d9a7f22acfb9d95a4436384993eb","FIXTURE-Y-CPP-pin.json":"f7d65ed72c3dda02f976aeaa8533e16e8a65d9a7f22acfb9d95a4436384993eb","FIXTURE-Y-PP-main.dat":"19bc49d49e886783cab6b8801d24fb8a18400ea1172fa1bca355752261cda70c","FIXTURE-Y-PP-pin.dat":"19bc49d49e886783cab6b8801d24fb8a18400ea1172fa1bca355752261cda70c","FIXTURE-Y-noCPP-main.json":"0cb654b7d28712b9ca6b47fbfd9d2a15182c1a394c0896fb62f6e3c2966e7de3","FIXTURE-Y-noCPP-pin.json":"0cb654b7d28712b9ca6b47fbfd9d2a15182c1a394c0896fb62f6e3c2966e7de3","F_cpp.casino":"578c3a3893a37001c3e26698831a0a7e0c1195e87ce445c8877381b7c27d9e8d","F_cpp.molpro":"34b528f95c83174bcba4afd35e0225f1b3907a693174d4b714fc487c0ea778d4","GENERIC-WRITER-PROXY.dat":"6d4c2110b239ca0bcf155435232ecbe174a7fd18ef0beffa8330ef5f74a4fd1b","Li-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","Li_cpp.casino":"8315ccdd9e31aa29aeb779b22b5e4266ea068c5f5d37ebb654ba281c4569ad85","Li_cpp.molpro":"b357a4322a9fa9a31308f37ed5af3eeb1baa7b304af1ac29c65bc1b19505d1b0","MOLECULE30-BINDING.md":"6b1ef559261f6e801fe10ce67a4ebf89cbf3fc52c54b9267f052c3c6400bf385","N-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","N_cpp.casino":"bae64c4fd63634864ee11c5b8e532d1e3730aaca83c248ad6ce86aa19320081a","N_cpp.molpro":"da34d87f25fa02428371b70f49069c0167bc9add6b9c31ea070386fd31008b97","O-author.txt":"f9e46724e9f5555a0fadbb22cde9cb17eab7ddb5fac92ac6223a0e79c32752dc","O_cpp.casino":"a2132693fc04a717af72b1a93d632660be755ea01635a7e0a658d31260318c48","O_cpp.molpro":"3f49f25f233e22f30c30508815cbb30c46d59d8320d0cb71ac2a4279d20d4df4","POSTCLAIM-AUDIT.json":"56b3c6ce4240733bb6f7fed7ff5b1ddd9fda628a0577ddb100ca39fc824d1878","PRECLAIM-AUDIT.json":"c2aef026a8c58c8f904fc83c3b5ff8115a69d82fd400c4a571bd5ebc0613df26","REVIEW.md":"fdccb7b1744bf70ccb6737ffaa6dbeabb2ec83bf6ba5635d2d6ce1bc800a7d29","ROSTER.json":"f163806beb9a9c7f83de010639649660c16529a4a397f01919286176e2a129ba","RULES-main.md":"e12e47ac39525872a3b066e90a8c4ad82f7939fa4b585019321c629b9b47d5ac","RULES-pin.md":"e12e47ac39525872a3b066e90a8c4ad82f7939fa4b585019321c629b9b47d5ac","SOURCE-0-cpp-main.json":"8dde79dfd9f97846260bde7029178890d9c910487dee7cc880028baf25547631","SOURCE-0-cpp-pin.json":"8dde79dfd9f97846260bde7029178890d9c910487dee7cc880028baf25547631","SOURCE-0-nocpp-main.json":"c226e3a31a69e7de048399c81816ff96ff5e48ec5ceeb553e6e11e68d2a9b182","SOURCE-0-nocpp-pin.json":"c226e3a31a69e7de048399c81816ff96ff5e48ec5ceeb553e6e11e68d2a9b182","SOURCE-1-cpp-main.json":"6ee9b71802ef018e2d9058c55fb7068959f836479e86ea8961876bf496c9750d","SOURCE-1-cpp-pin.json":"6ee9b71802ef018e2d9058c55fb7068959f836479e86ea8961876bf496c9750d","SOURCE-1-nocpp-main.json":"1599900af3516153cc93fd9faba43a5f8c0c3f37f607c8fc3b1b4c1113b5c308","SOURCE-1-nocpp-pin.json":"1599900af3516153cc93fd9faba43a5f8c0c3f37f607c8fc3b1b4c1113b5c308","SOURCE-10-cpp-main.json":"8faa718bf63158bb67631ec5c3319c21a78f3e71bb1d48a2ede4d378882ddd4e","SOURCE-10-cpp-pin.json":"8faa718bf63158bb67631ec5c3319c21a78f3e71bb1d48a2ede4d378882ddd4e","SOURCE-10-nocpp-main.json":"15027b5862c840211ce9487165bf613447dd841f9d7a02577b808381d52afd6b","SOURCE-10-nocpp-pin.json":"15027b5862c840211ce9487165bf613447dd841f9d7a02577b808381d52afd6b","SOURCE-11-cpp-main.json":"3119dffd0473a98b497b749d5b7e7198691eacb43fce6925a65aedffb303c537","SOURCE-11-cpp-pin.json":"3119dffd0473a98b497b749d5b7e7198691eacb43fce6925a65aedffb303c537","SOURCE-11-nocpp-main.json":"eadc9b1ff56fdf3668db911022fd2ee52b8c1e9bc2061af497241c1055ccd458","SOURCE-11-nocpp-pin.json":"eadc9b1ff56fdf3668db911022fd2ee52b8c1e9bc2061af497241c1055ccd458","SOURCE-12-cpp-main.json":"6a18af38d514feb93dbe08e7463caf3612cfda8277a9254f476990415cc1516f","SOURCE-12-cpp-pin.json":"6a18af38d514feb93dbe08e7463caf3612cfda8277a9254f476990415cc1516f","SOURCE-12-nocpp-main.json":"ab82c00a505cef9888bb6e48082c335b2a151eb338e7037cda54df224e3ba2a5","SOURCE-12-nocpp-pin.json":"ab82c00a505cef9888bb6e48082c335b2a151eb338e7037cda54df224e3ba2a5","SOURCE-13-cpp-main.json":"03fc27df07eb2e1977e2a53f88dc5ce02559a630f5825b8d707d697017bf0d7f","SOURCE-13-cpp-pin.json":"03fc27df07eb2e1977e2a53f88dc5ce02559a630f5825b8d707d697017bf0d7f","SOURCE-13-nocpp-main.json":"581b3482d2e332402e4d1bf56ed97dce65d15861de3fbcad4a9162d31bce27ef","SOURCE-13-nocpp-pin.json":"581b3482d2e332402e4d1bf56ed97dce65d15861de3fbcad4a9162d31bce27ef","SOURCE-2-cpp-main.json":"1441a50203bc5f31560c212b92cc05e4a70b61af39c236f7a75d4518cc08ad37","SOURCE-2-cpp-pin.json":"1441a50203bc5f31560c212b92cc05e4a70b61af39c236f7a75d4518cc08ad37","SOURCE-2-nocpp-main.json":"c904a333896735e65256cf7d5fa641716c4204e0c48820eff3be5347bad20252","SOURCE-2-nocpp-pin.json":"c904a333896735e65256cf7d5fa641716c4204e0c48820eff3be5347bad20252","SOURCE-3-cpp-main.json":"6103b459013551089a8a45ee51d47680bb7b1327748756c0b723a3b6efd891cf","SOURCE-3-cpp-pin.json":"6103b459013551089a8a45ee51d47680bb7b1327748756c0b723a3b6efd891cf","SOURCE-3-nocpp-main.json":"fa55a13d959a49cbfbeabd260020daf46af642f033ba48972bde1bf42cd95617","SOURCE-3-nocpp-pin.json":"fa55a13d959a49cbfbeabd260020daf46af642f033ba48972bde1bf42cd95617","SOURCE-4-cpp-main.json":"2258749d6c88a285c07fa022ad385c3d9962582e3a3e154c5a1ee9f8ecd03c88","SOURCE-4-cpp-pin.json":"2258749d6c88a285c07fa022ad385c3d9962582e3a3e154c5a1ee9f8ecd03c88","SOURCE-4-nocpp-main.json":"f0497d75a8c785d41f16b97aebbf0ceccd9caca940af8bbd626b61c7f8fd1dfb","SOURCE-4-nocpp-pin.json":"f0497d75a8c785d41f16b97aebbf0ceccd9caca940af8bbd626b61c7f8fd1dfb","SOURCE-5-cpp-main.json":"0d067396c5fc160064d36417a62d5cbac09c424b3c3fcc4e6f9dd19a45c59814","SOURCE-5-cpp-pin.json":"0d067396c5fc160064d36417a62d5cbac09c424b3c3fcc4e6f9dd19a45c59814","SOURCE-5-nocpp-main.json":"3ed47bb3123d86717830ce62789422dfcfce2db30040a31cec68cce1a196763a","SOURCE-5-nocpp-pin.json":"3ed47bb3123d86717830ce62789422dfcfce2db30040a31cec68cce1a196763a","SOURCE-6-cpp-main.json":"24837e913913c1f5bd39d25af3c444788239a4e4aa1098b1b2126a39e7955307","SOURCE-6-cpp-pin.json":"24837e913913c1f5bd39d25af3c444788239a4e4aa1098b1b2126a39e7955307","SOURCE-6-nocpp-main.json":"2d52b46ca4ca54425af693e3a4575acf5fab7391b4c126bfdba2495867ba0715","SOURCE-6-nocpp-pin.json":"2d52b46ca4ca54425af693e3a4575acf5fab7391b4c126bfdba2495867ba0715","SOURCE-7-cpp-main.json":"e8f5116402c0681e3057abc10ec087fc98d000331b5331f5b5ead2c6e770c6aa","SOURCE-7-cpp-pin.json":"e8f5116402c0681e3057abc10ec087fc98d000331b5331f5b5ead2c6e770c6aa","SOURCE-7-nocpp-main.json":"802bde99c9136e82cebcdd87f6a8949314bcad63369458eb7506cca716bb46e2","SOURCE-7-nocpp-pin.json":"802bde99c9136e82cebcdd87f6a8949314bcad63369458eb7506cca716bb46e2","SOURCE-8-cpp-main.json":"f2840bedc2c6d76cd2299a453de51d99a9d97cf2aa3333f6f31f42a93a80eb8f","SOURCE-8-cpp-pin.json":"f2840bedc2c6d76cd2299a453de51d99a9d97cf2aa3333f6f31f42a93a80eb8f","SOURCE-8-nocpp-main.json":"ce7bbd6d1a1cefca29659cf88a72b36024d349035be316d04679a7006937055a","SOURCE-8-nocpp-pin.json":"ce7bbd6d1a1cefca29659cf88a72b36024d349035be316d04679a7006937055a","SOURCE-9-cpp-main.json":"4048e42502334bda91bf4c65978deb4d74466b13efb39de907ba22fca1066102","SOURCE-9-cpp-pin.json":"4048e42502334bda91bf4c65978deb4d74466b13efb39de907ba22fca1066102","SOURCE-9-nocpp-main.json":"5c4463a5fd9fe7a8b6ff00b26b84ca7b543506136637dce2c99917fb7145d421","SOURCE-9-nocpp-pin.json":"5c4463a5fd9fe7a8b6ff00b26b84ca7b543506136637dce2c99917fb7145d421","pp_eCEPP_B":"c193ff3ff7b92b6840a7827539d59a7d4be82a4cedbdd4b2241a116f1375f05a","pp_eCEPP_Be":"b2e014ebce2d89357244d2ad18f5dc09bcdb3776d89b858796f5ebd1b6dd2394","pp_eCEPP_C":"faa0c2230c09f687e0068ed0ac70916471ddb250c47cd6f37300184503101621","pp_eCEPP_F":"7583d0cb84b0fe391e2056d872ae143a76b6cf246d224d4643f1982f643b6687","pp_eCEPP_Li":"b946a04c30a549a975c6f053ab57a5ad5b0b49c440fff287ba0ccbcfc2f258f1","pp_eCEPP_N":"53bb95657a672bbdaa7a07b77208aaf032c22f3f94ec6179417a9903bb11ae2a","pp_eCEPP_O":"0101854563795aa95e004b64ff2428aa3135196d1635a86ff2cff8f47e119d19"};COMMON=125
STAGE='eCEPP28-LaneB-actual-20270102';SCOPE='eCEPP28-noCPP-Gaussian-CPP-operator-order-first-upper';LANE='B'
CPU=4
NS=10**9;GENCAP=90*NS;TCAP=180*NS;COMBINED=900*NS;AS=256<<20;SCR=32<<20;EVID=28<<20;FREE=64<<20
CLK=('start_ns','start_mono_ns','hard_ns','hard_mono_ns','combined_start_ns','combined_start_mono_ns','combined_hard_ns','combined_hard_mono_ns')
STATIC=set(PINS)|{'checker.py','SOURCE-REVIEW.md','OWNERSHIP.json'}
ENTRY=lambda p:{'PRELOCK-'+p+'.sha256','AUTH-'+p+'.json',p+'.stdout',p+'.stderr'}
GFINAL=STATIC|ENTRY('GENERIC')|{'GENERIC.json','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin','GENERIC-monitor.json','GENERIC-root-receipt.json'}
TPRE=GFINAL|{'GENERIC-FINAL.sha256','GENERIC-REVIEW.md','TARGET-ADMISSION.json'}
TARGET=TPRE|ENTRY('TARGET')|{f'ROW-{i}.json' for i in range(28)}|{'TARGET.json'}
AUTH=None
def need(x,msg):
 if not x:raise ValueError(msg)
def h64(x):return type(x)is str and re.fullmatch('[0-9a-f]{64}',x) is not None
def sha(b):return hashlib.sha256(b).hexdigest()
def git(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def pairs(seq):
 d={}
 for k,v in seq:need(k not in d,'duplicate JSON');d[k]=v
 return d
def parse(b):return json.loads(b,parse_float=Decimal,object_pairs_hook=pairs,parse_constant=lambda _:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
def enc(x):return (json.dumps(x,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
def read(n):
 need(type(n)is str and re.fullmatch('[A-Za-z0-9][A-Za-z0-9._-]*',n) is not None,'role grammar');p=Path(n);z=p.lstat()
 need(stat.S_ISREG(z.st_mode) and z.st_nlink==1 and z.st_size<SCR,'regular role');fd=os.open(p,os.O_RDONLY|os.O_NOFOLLOW)
 with os.fdopen(fd,'rb') as f:
  a=os.fstat(f.fileno());b=f.read();q=os.fstat(f.fileno())
 k=lambda y:(y.st_dev,y.st_ino,y.st_size,y.st_mtime_ns,y.st_ctime_ns)
 need(k(z)==k(a)==k(q)==k(p.lstat()) and len(b)==z.st_size,'stable role')
 return b
def H(n):return sha(read(n))
def J(n):return parse(read(n))
def census():
 out={}
 for p in Path('.').iterdir():
  z=p.lstat();need(stat.S_ISREG(z.st_mode) and z.st_nlink==1,'stage file');out[p.name]=z.st_size
 return out
def size():return sum(census().values())
def elapsed():return max(time.time_ns()-AUTH['start_ns'],time.monotonic_ns()-AUTH['start_mono_ns'])
def remain():return min(AUTH['hard_ns']-time.time_ns(),AUTH['hard_mono_ns']-time.monotonic_ns())
def aggregate_remain():return min(AUTH['combined_hard_ns']-time.time_ns(),AUTH['combined_hard_mono_ns']-time.monotonic_ns())
def phase_live(a,w,m):
 need(a['start_ns']<=w<a['hard_ns'] and a['start_mono_ns']<=m<a['hard_mono_ns'] and w<a['combined_hard_ns'] and m<a['combined_hard_mono_ns'],'PHASE_CLOCK')
def projection(n,extra=0,row_bytes=0):
 need(type(n)is type(extra)is type(row_bytes)is int and min(n,extra,row_bytes)>=0 and row_bytes<=ROW_CAP and n+extra<EVID,'EVIDENCE_CAP');return n+extra
def roleclosure(got,want):need(got==want,'MANIFEST_CLOSURE')
def authcheck(a,expected,extra):
 need(set(a)==set(expected)|set(CLK)|extra and all(type(a[k])is type(v) and a[k]==v for k,v in expected.items()) and all(h64(a[k]) for k in extra),'AUTH_SCOPE')
def clockshape(a,cap):
 need(all(type(a[k])is int for k in CLK) and a['hard_ns']-a['start_ns']==a['hard_mono_ns']-a['start_mono_ns']==cap and a['combined_hard_ns']-a['combined_start_ns']==a['combined_hard_mono_ns']-a['combined_start_mono_ns']==COMBINED and a['combined_start_ns']<=a['start_ns']<a['hard_ns']<=a['combined_hard_ns'] and a['combined_start_mono_ns']<=a['start_mono_ns']<a['hard_mono_ns']<=a['combined_hard_mono_ns'],'PHASE_CLOCK')
def guard(extra=0):
 phase_live(AUTH,time.time_ns(),time.monotonic_ns())
 need(os.sched_getaffinity(0)=={CPU} and resource.getrlimit(resource.RLIMIT_AS)==(AS,AS) and resource.getrlimit(resource.RLIMIT_FSIZE)==(SCR,SCR) and resource.getrlimit(resource.RLIMIT_CPU)==((90,90) if AUTH['status']=='AUTHORIZED-GENERIC-ONLY' else (180,180)) and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024<AS,'inherited limits')
 projection(size(),extra);need(size()+extra<SCR and shutil.disk_usage('.').free>=FREE+extra,'EVIDENCE_CAP')
ROW_CAP=128*1024;ROOT_RESERVE=131072;PROOF_RESERVE=28*ROW_CAP+131072
PROXY_SHA=PINS['GENERIC-WRITER-PROXY.dat']
def write_bytes(n,b):
 guard(len(b))
 with open(n,'xb') as f:need(f.write(b)==len(b),'write');f.flush();os.fsync(f.fileno())
 need(read(n)==b,'write readback');guard();return sha(b),len(b)
def write(n,x):return write_bytes(n,enc(x))
def validate_proxy(b):need(len(b)==ROW_CAP and sha(b)==PROXY_SHA,'WRITER_PROXY')
def proxy():
 b=read('GENERIC-WRITER-PROXY.dat');validate_proxy(b);need(b.startswith(b'ECEPP28 GENERIC WRITER CAPACITY PROXY ONLY; NOT A PHYSICAL PROOF\n'),'WRITER_PROXY');return b
def manifest(n,roles,digest):
 b=read(n);need(sha(b)==digest,'manifest SHA');d={}
 for l in b.decode('ascii').splitlines():
  m=re.fullmatch('([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9._-]*)',l);need(m is not None and m[2] not in d,'manifest grammar');d[m[2]]=m[1]
 roleclosure(set(d),roles);need(b==''.join(d[k]+'  '+k+'\n' for k in sorted(d)).encode(),'MANIFEST_CLOSURE')
 need(all(H(n)==h for n,h in d.items()),'manifest members');return d

def static(m):
 need(len(PINS)==COMMON and all(m[n]==h for n,h in PINS.items()) and sha(''.join(m[n]+'  '+n+'\n' for n in sorted(PINS)).encode())==MAN,'common roles')
 for n,g in {'CLAIM.md':CG,'CURRENT-LOWER.csv':LO,'CURRENT-UPPER.md':UP,'RULES-main.md':RG,'RULES-pin.md':RG}.items():need(git(read(n))==g,'literal Git pin')
 need(H('CLAIM.md')==CS and H('POSTCLAIM-AUDIT.json')==AUD and read('RULES-main.md')==read('RULES-pin.md'),'claim/rules twin')
 a=J('POSTCLAIM-AUDIT.json');need(a['status']=='PASS_SOURCE_ONLY' and a['claim_commit']==CLAIM and a['claim_git']==CG and a['upper_git']==UP and a['lower_git']==LO and a['actual_science'] is False and all(x['exact'] is True for x in a['readbacks']),'postclaim source')
 need(J('OWNERSHIP.json')==dict(claim_commit=CLAIM,claim_git=CG,claim_sha256=CS,postclaim_audit_sha256=AUD,current_lower_git=LO,current_upper_git=UP,lane=LANE,cpu=CPU,scope=SCOPE,stage=STAGE,source_review_sha=m['SOURCE-REVIEW.md']),'ownership')
 mf=read('FIXTURE-MANIFEST.sha256');roles={}
 for l in mf.decode('ascii').splitlines():
  v,n=l.split('  ',1);need(n not in roles and h64(v),'fixture manifest');roles[n]=v
 need(len(roles)==25 and all(n in PINS and h==PINS[n]==H(n) for n,h in roles.items()),'fixture identity')
D=1<<256;ZERO=(0,0);ONE=(D,D);ALPHA=F(1,16)
def ceil(n,d):
 need(d>0,'positive division denominator');return -((-n)//d)
def iv(q):
 q=F(q)*D;return q.numerator//q.denominator,ceil(q.numerator,q.denominator)
def check(a):
 need(type(a)is tuple and len(a)==2 and all(type(x)is int and abs(x).bit_length()<=4096 for x in a) and a[0]<=a[1],'directed interval');return a
def add(a,b):return check((a[0]+b[0],a[1]+b[1]))
def neg(a):return check((-a[1],-a[0]))
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 v=[x*y for x in a for y in b];return check((min(v)//D,ceil(max(v),D)))
def scale(a,q):
 q=F(q);v=[x*q.numerator for x in a];return check((min(v)//q.denominator,ceil(max(v),q.denominator)))
def div(a,b):
 need(b[0]>0,'positive interval divisor')
 v=[F(x*D,y) for x in a for y in b];l,h=min(v),max(v);return check((l.numerator//l.denominator,ceil(h.numerator,h.denominator)))
def isum(v):
 t=ZERO
 for x in v:t=add(t,x)
 return t
def bisect_floor(n):
 need(type(n)is int and n>=0,'integer square domain')
 if n==0:return 0
 lo,hi=0,1<<((n.bit_length()+1)//2)
 while hi-lo>1:
  mid=(lo+hi)//2
  if mid*mid<=n:lo=mid
  else:hi=mid
 need(lo*lo<=n<(lo+1)*(lo+1),'adjacent square proof')
 return lo
def root(a):
 need(a[0]>=0,'nonnegative radical');n=a[0]*D;m=a[1]*D;l=bisect_floor(n);h=bisect_floor(m)
 return check((l,h+int(h*h!=m)))
def contains(a,q):return F(a[0],D)<=F(q)<=F(a[1],D)
def overlap(a,b):return max(a[0],b[0])<=min(a[1],b[1])
def export(a):return [str(F(x,D)) for x in a]
def atan_recip(n):
 s=sum((F((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(256)),F(0))
 return iv(s)[0],iv(s+F(1,513*n**513))[1]
def pi():
 p=scale(add(atan_recip(2),atan_recip(3)),4)
 need(F(3)<F(p[0],D)<=F(p[1],D)<F(22,7),'directed pi')
 return p
def power_half(base,p2):
 need(base>0 and type(p2)is int and p2>=0,'half power domain')
 r=iv(base**(p2//2));return mul(r,root(iv(base))) if p2&1 else r
def gamma2(n):
 need(type(n)is int and n>=1,'gamma recurrence domain')
 if n%2==0:return F(math.factorial(n//2-1)),False
 r=F(1)
 for i in range(1,n,2):r*=F(i,2)
 return r,True
def gamma_ratio(n,d,p):
 a,x=gamma2(n);b,y=gamma2(d);r=iv(a/b)
 if x and not y:return mul(r,root(p))
 if y and not x:return div(r,root(p))
 return r
def radial(l,k,beta,p):
 need(l in (0,1) and type(l)is int and type(k)is int and k in (-1,0,1) and beta>=0,'radial domain')
 q=2*ALPHA
 if k==0 and beta==0:return ONE # same normalized numerator and denominator analytically cancel
 n=2*l+k+3;d=2*l+3
 return mul(div(power_half(q,d),power_half(q+beta,n)),gamma_ratio(n,d,p))
def kinetic(l):
 need(type(l)is int and l in (0,1),'orbital angular momentum');return ALPHA*(F(3,2)+l)
def orbital_overlap(i,j):
 need(type(i)is type(j)is int and 0<=i<4 and 0<=j<4,'orbital indices')
 axes=[a-1 for a in (i,j) if a]
 powers=[axes.count(k) for k in range(3)]
 if any(n&1 for n in powers):return F(0)
 v=F(2**(len(axes)//2))
 for n in powers:
  for q in range(1,n,2):v*=F(q,2)
 return v
def metric():return [[orbital_overlap(i,j) for j in range(4)] for i in range(4)]
# Laplace representation: u=(1+2t²)^-1. Tilted x/y coordinate covariance is
# (1+u)/4 within either side, (1-u)/4 cross sides, zero for different axes.
# Wick matching recursively builds polynomial in u, not the m,d radial moment expansion.
def polyadd(a,b):
 out=[F(0)]*max(len(a),len(b))
 for i,v in enumerate(a):out[i]+=v
 for i,v in enumerate(b):out[i]+=v
 return out
def polymul(a,b):
 out=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):out[i+j]+=x*y
 return out
def wick(f):
 if not f:return [F(1)]
 if len(f)&1:return [F(0)]
 out=[F(0)]
 for j in range(1,len(f)):
  if f[0][1]!=f[j][1]:continue
  cross=1 if f[0][0]==f[j][0] else -1
  out=polyadd(out,polymul([F(1,4),F(cross,4)],wick(f[1:j]+f[j+1:])))
 return out
def laplace_moment(j):
 need(type(j)is int and j>=0,'Laplace moment')
 r=F(1)
 for k in range(1,j+1):r*=F(2*k,2*k+1)
 return r
def coefficient(key):
 need(type(key)is tuple and len(key)==4 and all(type(x)is int and 0<=x<4 for x in key),'Coulomb orbital key')
 f=tuple((i//2,a-1) for i,a in enumerate(key) if a)
 poly=wick(f)
 if len(f)%2:return F(0)
 # sqrt(2a) * 2/sqrt(pi) * integral(dt) with 1/sqrt(2) outside
 return 2*2**(len(f)//2)*sum((v*laplace_moment(j) for j,v in enumerate(poly)),F(0))
def coulomb_table():
 keys=list(product(range(4),repeat=4));d={k:coefficient(k) for k in keys};validate_table(d);return d
def validate_table(d):
 need(type(d)is dict and set(d)==set(product(range(4),repeat=4)),'full Coulomb table')
 for (i,j,k,l),v in d.items():
  need(type(v)is F and v==d[j,i,k,l]==d[k,l,i,j]==d[i,j,l,k],'COULOMB_PERMUTATION')
def occupations(up,dn):
 need(type(up)is type(dn)is int and 0<=dn<=up<=4 and up>=1,'spin prefixes')
 return tuple([(0,i) for i in range(up)]+[(1,i) for i in range(dn)])
def validate_occ(occ,up,dn):
 need(occ==occupations(up,dn) and set(i for s,i in occ if s==1)<=set(i for s,i in occ if s==0),'OCCUPATION')
def expected_pairs(n):return tuple(combinations(range(n),2))
def validate_pair_keys(keys,n):
 need(keys==expected_pairs(n),'PAIR_CENSUS')
def pair_coefficient(occ,i,j,tab):
 s,a=occ[i];t,b=occ[j];J=tab[a,a,b,b];K=tab[a,b,a,b] if s==t else F(0)
 need(J>=0 and K>=0,'positive direct/exchange coefficient')
 return J,K,J-K
def validate_pair_values(v,occ,i,j,tab):
 need(v==pair_coefficient(occ,i,j,tab),'PAIR_SPIN_SIGN')
def pair_sum(values,keys,n,mult=1):
 validate_pair_keys(keys,n);need(mult==1 and len(values)==len(keys),'PAIR_TOTAL_FACTOR');return sum(values,F(0))
# Fixed 256-bit decimal/binary64 coordinate proof and independent positive Laplace Boys series.
def decode64(b):
 e=(b>>52)&2047;m=b&((1<<52)-1);need(e!=2047,'BINARY64_CELL')
 if e:m+=1<<52
 q=F(m)*F(2)**((e if e else 1)-1075)
 return -q if b>>63 else q
def cell64(q,b):
 q=F(q);v=decode64(b)
 if v==0:lo,hi=-F(1,2**1074),F(1,2**1074)
 elif v>0:lo,hi=decode64(b-1),decode64(b+1)
 else:lo,hi=decode64(b+1),decode64(b-1)
 l,h=(lo+v)/2,(hi+v)/2
 need(l<=q<=h and (l<q<h or b%2==0),'BINARY64_CELL');return v
def binary64(q):
 b=int.from_bytes(struct.pack('>d',float(q)),'big');return cell64(q,b),b
def tokenq(t,synthetic):
 need(type(t)is int or (type(t)is str and re.fullmatch(r'-?\d+\.\d{1,'+str(39 if synthetic else 24)+r'}',t) is not None),'SOURCE_GEOMETRY')
 q=F(t);need(abs(q)<=16 and (q==0 or abs(q)>=F(1,128)),'SOURCE_GEOMETRY');return q
def validate_hull(q,v,h):
 need(h==(iv(min(q,v))[0],iv(max(q,v))[1]),'COORDINATE_HULL')
def coordinates(geom,synthetic):
 out=[];hulls=[]
 for i,z in enumerate(geom):
  a=[];b=[];bits=[];qs=[]
  for t in z['r']:
   q=F(t);v,k=binary64(q);h=(iv(min(q,v))[0],iv(max(q,v))[1]);validate_hull(q,v,h)
   a.append(h);b.append(str(v));bits.append(f'{k:016x}');qs.append(str(q))
  hulls.append(a);out.append(dict(site=i,el=z['el'],tokens=z['r'],decimal=qs,binary64=b,binary64_bits=bits,hulls=[export(x)for x in a]))
 return hulls,out
def square(a):
 l,h=a;z=0 if l<=0<=h else min(l*l,h*h)
 return check((z//D,ceil(max(l*l,h*h),D)))
def distance(v):return isum(square(x)for x in v)
def displacement(x,y):return [sub(a,b)for a,b in zip(x,y)]
def validate_displacement(d,x,y):need(d==displacement(x,y),'H_DISPLACEMENT')
def positive_exp_point(x):
 need(0<=x<=16*D,'BOYS_DOMAIN');a=(x,x);t=ONE;s=t
 for j in range(1,128):
  t=scale(mul(t,a),F(1,j));s=add(s,t)
 t=scale(mul(t,a),F(1,128));u=add(s,scale(t,F(129,113)))
 return div(ONE,(s[0],u[1]))
def boys_point(x,k):
 need(type(k)is int and k in (0,1,2) and 0<=x<=16*D,'BOYS_DOMAIN')
 if x==0:return iv(F(1,2*k+1))
 a=(x,x);t=iv(F(1,2*k+1));s=t
 # t_j = x^j I_j,k / j!, so t_j/t_(j-1)=2x/(2j+2k+1).
 for j in range(1,128):
  t=scale(mul(t,a),F(2,2*j+2*k+1));s=add(s,t)
 t=scale(mul(t,a),F(2,257+2*k));u=add(s,scale(t,F(129,113)))
 return mul((s[0],u[1]),positive_exp_point(x))
def boys(t,k):
 need(0<=t[0]<=t[1]<=16*D,'BOYS_DOMAIN')
 return check((boys_point(t[1],k)[0],boys_point(t[0],k)[1]))
def h_info(d,p):
 r2=[square(x)for x in d];t=scale(isum(r2),2*ALPHA);f=[boys(t,k)for k in range(3)]
 return r2,t,f,scale(root(div(iv(2*ALPHA),p)),2)
def h_value(j,info):
 r2,t,f,C=info
 return neg(mul(C,f[0] if j==0 else add(sub(f[0],f[1]),scale(mul(r2[j-1],f[2]),4*ALPHA))))
def validate_h_term(v,j,info):need(v==h_value(j,info),'H_ATTRACTION_TERM')
def validate_h_keys(keys,occ,heavy,sites):need(keys==[(i,j)for i in range(len(occ))for j in range(sites)if j!=heavy],'H_ATTRACTION_CENSUS')
def h_attractions(hulls,heavy,occ,p):
 data={};raw=[]
 for j,x in enumerate(hulls):
  if j==heavy:continue
  d=displacement(x,hulls[heavy]);validate_displacement(d,x,hulls[heavy]);info=h_info(d,p);data[j]=info
  raw.append(dict(site=j,heavy=heavy,displacement=[export(a)for a in d],squared_components=[export(a)for a in info[0]],t=export(info[1]),boys=[export(a)for a in info[2]],C=export(info[3])))
 terms=[];values=[];keys=[]
 for i,(spin,orb) in enumerate(occ):
  for j,info in data.items():
   v=h_value(orb,info);validate_h_term(v,orb,info);keys.append((i,j));values.append(v)
   terms.append(dict(key=[i,j],spin=spin,orbital=orb,value=export(v)))
 validate_h_keys(keys,occ,heavy,len(hulls));return isum(values),terms,raw
def nuclear_value(a,b,za,zb):
 d=displacement(a,b);r2=distance(d);need(r2[0]>0,'NUCLEAR_DISTANCE')
 return scale(div(ONE,root(r2)),za*zb),d,r2
def validate_nuclear_term(v,num,a,b,za,zb):
 need(num==za*zb and v==nuclear_value(a,b,za,zb)[0],'NUCLEAR_PAIR_TERM')
def validate_nuclear_keys(keys,n):need(keys==list(combinations(range(n),2)),'NUCLEAR_PAIR_CENSUS')
def nuclear(hulls,heavy,Q):
 ch=[Q if i==heavy else 1 for i in range(len(hulls))];terms=[];values=[];keys=[]
 for i,j in combinations(range(len(hulls)),2):
  v,d,r2=nuclear_value(hulls[i],hulls[j],ch[i],ch[j]);num=ch[i]*ch[j];validate_nuclear_term(v,num,hulls[i],hulls[j],ch[i],ch[j]);keys.append((i,j));values.append(v)
  terms.append(dict(key=[i,j],charges=[ch[i],ch[j]],numerator=num,difference=[export(a)for a in d],squared_distance=export(r2),distance=export(root(r2)),value=export(v)))
 validate_nuclear_keys(keys,len(hulls));return isum(values),terms
HEAVY_Z={'Li':3,'Be':4,'B':5,'C':6,'N':7,'O':8,'F':9,'X':6,'Y':3}
def valence(Q,Z,core,nH,N):
 need(all(type(x)is int for x in (Q,Z,core,nH,N)) and core==2 and Q==Z-core>0 and 0<=nH<=4 and N==Q+nH,'HEAVY_VALENCE')

CHANNELS=('Vd','Vs-Vd','Vp-Vd')
POWERS=((1,2,2,2,2,3),(2,)*6,(2,)*6)
DEC=r'[+-]?\d+(?:\.\d{1,20})?'
def dec(t,why):
 need(type(t)is str and re.fullmatch(DEC,t) is not None,why);return F(t)
def pp_parse(raw,el,Q):
 lines=raw.decode('ascii').splitlines();need(len(lines)==22,'CHANNEL_CENSUS')
 need([v.strip()for v in lines[0].split(',')]==['ECP',el,'2','2','0'],'CORE_HEADER')
 table=[]
 for i,(label,powers) in enumerate(zip(CHANNELS,POWERS)):
  hd=lines[1+7*i];m=re.fullmatch(r'\s*(\d+)\s*;\s*!\s*([A-Za-z-]+)\s*',hd)
  need(m is not None and m[2]==label,'CHANNEL_GRAMMAR');need(m[1]=='6','CHANNEL_CENSUS')
  rows=[]
  for k,powr in enumerate(powers):
   l=lines[2+7*i+k];need(l.strip().endswith(';'),'COEFFICIENT_COLUMNS');v=[t.strip()for t in l.strip()[:-1].split(',')]
   need(len(v)==3,'COEFFICIENT_COLUMNS');need(v[0]==str(powr),'COEFFICIENT_POWER')
   b=dec(v[1],'COEFFICIENT_BETA');c=dec(v[2],'COEFFICIENT_COLUMNS');need(0<b<=1000,'COEFFICIENT_BETA');need(abs(c)<=10**7,'COEFFICIENT_COLUMNS')
   rows.append((powr,b,c))
  table.append((label,tuple(rows)))
 need(table[0][1][0][2]==Q,'LOCAL_SINGULAR_SPLIT');return tuple(table)
def selected_terms(l,table):
 need(type(l)is int and l>=0,'angular channel')
 return [(label,n,b,c)for label,rows in table if label=='Vd' or (l==0 and label=='Vs-Vd') or (l==1 and label=='Vp-Vd')for n,b,c in rows]
def validate_term_selection(l,table,keys):need(keys==selected_terms(l,table),'PROJECTOR_SELECTION')
def term_value(c,r):return scale(r,c)
def validate_term(v,c,r):need(v==term_value(c,r),'SIGNED_RADIAL_TERM')
def onebody(l,Q,table,p):
 keys=selected_terms(l,table);validate_term_selection(l,table,keys)
 K=iv(kinetic(l));nuc=scale(radial(l,-1,F(0),p),-Q);u=add(K,nuc);terms=[]
 for ch,rows in table:
  for n,b,c in rows:
   ri=radial(l,n-2,b,p);v=term_value(c,ri);validate_term(v,c,ri);sel=(ch,n,b,c) in keys;co=v if sel else ZERO;u=add(u,co)
   terms.append(dict(channel=ch,n=n,beta=str(b),coefficient=str(c),radial=list(map(str,ri)),radial_signed=list(map(str,v)),selected=sel,value=list(map(str,co))))
 need(len(terms)==18,'CHANNEL_CENSUS')
 return u,dict(l=l,kinetic=export(K),nuclear=export(nuc),terms=terms,total=export(u))
def cpp_params(casino,molpro,el,synthetic):
 c=casino.decode('ascii').splitlines();need(len(c)==3 and c[0].strip()=='Core polarization terms        ! Append to tabulated pseudopotential file.','CPP_FORMAT')
 a=c[1].split();b=c[2].split();need(len(a)==2 and len(b)==3,'CPP_FORMAT')
 alpha=dec(a[0],'CPP_ALPHA');rad=[dec(v,'CPP_CUTOFF')for v in a[1:]+b]
 need(all(v>0 and v==rad[0]for v in rad),'CPP_CUTOFF')
 m=molpro.decode('ascii').strip();need(m.endswith(';'),'CPP_FORMAT');v=[x.strip()for x in m[:-1].split(',')]
 need(len(v)==6 and v[0]==el and v[1]=='2' and v[3]==v[4]=='','CPP_FORMAT')
 aa=dec(v[2],'CPP_ALPHA');gamma=dec(v[5],'CPP_CUTOFF')
 need(alpha==aa and (alpha>0 or synthetic and alpha==0),'CPP_ALPHA');need(gamma>0,'CPP_CUTOFF')
 return dict(alpha=str(alpha),radii=list(map(str,rad)),optional_terms_empty=True,casino_equal_positive_cutoffs=True,alpha_equal=True,casino_alpha_token=a[0],casino_cutoff_tokens=a[1:]+b,molpro_alpha_token=v[2],molpro_gamma_token=v[5],gamma=str(gamma),molpro_type=2,blank_optional_terms=True)
def vector_cpp(alpha,e,h):
 need(alpha>=0,'CPP_ALPHA');f=tuple(sum((v[k] for v in e),F(0))-sum((v[k] for v in h),F(0)) for k in range(3))
 return -alpha*sum(v*v for v in f)/2,-alpha*sum(v*v for r in e for v in r)/2
def order_sign(correction,direction):
 need(correction<=0 and direction=='E_CPP<=E_noCPP','CPP_ORDER')
VNO="eCEPP (Trail and Needs) without its core-polarization term (the paper's eCEPP*)"
VCPP="eCEPP (Trail and Needs) with its core-polarization term, parameters from the SI of J. Chem. Phys. 146, 204107"
def variant(el,model,kind):return (VNO if kind=='nocpp' else VCPP)+('; on '+el+' only, H all-electron' if model=='Molecule' else '')
def tokenize(x):
 if type(x)is Decimal:return str(x)
 if type(x)is list:return [tokenize(y)for y in x]
 if type(x)is dict:return {k:tokenize(v)for k,v in x.items()}
 return x
def metadata(x):
 z=tokenize(x);return {k:({n:v for n,v in z[k].items()if n!='variant'}if k=='params' else z[k])for k in z if k not in ('instance_id','rows')}
def fixed_ids():
 return [v[k]['id']for v in J('ROSTER.json')['pairs']for k in ('nocpp','cpp')]
def normalized(m,kind,base,synthetic):
 p=base['params'];model=base['model'];N=base['n_electrons'];core=p['core_electrons'];up=p['N_up'];dn=p['N_dn']
 if model=='Atom':el=p['element'];Z=p['Z'];geom=[dict(el=el,r=[0,0,0])];nH=0;heavy=0;factor=1
 else:
  geom=p['geometry'];hits=[(i,z['el'])for i,z in enumerate(geom)if z['el']!='H'];need(len(hits)==1,'SOURCE_GEOMETRY');heavy,el=hits[0];Z=HEAVY_Z.get(el,0);nH=len(geom)-1;factor=N
 Q=Z-core;valence(Q,Z,core,nH,N)
 need(type(up)is type(dn)is int and 0<=dn<=up<=4 and up>=1 and up+dn==N,'SOURCE_SPIN_COUNT')
 l=m['lower'];need(F(l['storage_per_physical_factor'])==factor and F(l['physical_lower_exact'])*factor==F(l['storage_total_lower_exact']),'STORAGE_FACTOR')
 return dict(id=m['id'],model=model,N=N,N_up=up,N_dn=dn,Q=Q,heavy_Z=Z,core=core,element=el,nH=nH,heavy=heavy,source_git=m['source_git'],source_sha=m['source_sha'],source_bytes=m['source_bytes'],variant=m['variant'],factor=factor,active_lower=l['physical_lower_exact'],raw_lower=l['storage_total_lower_exact'],lower_proof=l['proof_key'],geometry_tokens=geom,kind=kind,base=base,synthetic=synthetic)
def source(main,pin,r,synthetic):
 need(type(synthetic)is bool and (r['synthetic'] is synthetic) and (r['id'].startswith('SYNTHETIC-') if synthetic else r['id'] in fixed_ids()),'TARGET_SOURCE_SCOPE')
 need(main==pin,'SOURCE_TWIN');need(len(main)==r['source_bytes'] and sha(main)==r['source_sha'] and git(main)==r['source_git'],'SOURCE_DIGEST')
 x=parse(main);need(set(x)=={'model','lattice','n_sites','boundary','n_electrons','params','instance_id','rows'} and type(x['rows'])is list,'SOURCE_KEYS')
 need(x['model']==r['model'] and x['lattice']==('atom'if r['model']=='Atom'else'molecule') and x['boundary']=='O' and x['instance_id']==r['id'],'SOURCE_MODEL')
 p=x['params'];need(type(p)is dict and set(p)==set(r['base']['params'])|{'variant'},'SOURCE_KEYS')
 need(p['basis']=='none','SOURCE_BASIS')
 need(type(x['n_electrons'])is type(p['N_up'])is type(p['N_dn'])is int and x['n_electrons']==r['N']==p['N_up']+p['N_dn'] and p['N_up']==r['N_up'] and p['N_dn']==r['N_dn'],'SOURCE_SPIN_COUNT')
 need(p['variant']==r['variant']==variant(r['element'],r['model'],r['kind']),'SOURCE_VARIANT')
 need(p['charge']==0 and type(p['charge'])is type(p['core_electrons'])is int and p['core_electrons']==2 and type(x['n_sites'])is int and metadata(x)==r['base'],'SOURCE_GEOMETRY')
 if r['model']=='Molecule':
  g=tokenize(p['geometry']);need(g==r['geometry_tokens'] and x['n_sites']==len(g)==r['nH']+1,'SOURCE_GEOMETRY')
  for z in g:
   need(set(z)=={'el','r'} and type(z['r'])is list and len(z['r'])==3 and z['el'] in (r['element'],'H'),'SOURCE_GEOMETRY')
   for t in z['r']:tokenq(t,synthetic)
 else:need(x['n_sites']==1 and p['Z']==r['heavy_Z'] and p['element']==r['element'],'SOURCE_GEOMETRY')
 validate_occ(occupations(r['N_up'],r['N_dn']),r['N_up'],r['N_dn']);return x
def matched(a,b,pa,pb):
 need(a['kind']=='nocpp' and b['kind']=='cpp' and a['variant']==variant(a['element'],a['model'],'nocpp') and b['variant']==variant(b['element'],b['model'],'cpp') and a['base']==b['base'] and a['id']!=b['id'],'PAIR_SOURCE_MATCH')
 need((a['synthetic'] and a['id'].endswith('-noCPP') and b['id']==a['id'][:-5]+'CPP') or (not a['synthetic'] and a['id'].endswith('_eceppnocpp') and b['id']==a['id'][:-5]),'PAIR_SOURCE_MATCH')
 need(pa==pb and h64(pa),'PAIR_PP_IDENTITY')
def physical_meta():
 d=J('ROSTER.json');need(d['status']=='SOURCE-ONLY' and d['official_pin']=='f2283a201671bef7c400e7f188434dd687e2d278' and d['primary_pin']=='53ce88fd4a18a49ccba6958ea399de7800c56561' and len(d['pairs'])==14,'roster')
 out=[]
 for i,x in enumerate(d['pairs']):
  need(x['index']==i and x['match_except_instance_variant_and_rows'] is True,'roster pair')
  r=normalized(x['nocpp'],'nocpp',x['base_metadata'],False);s=normalized(x['cpp'],'cpp',x['base_metadata'],False)
  for k,v in [('nocpp',r),('cpp',s)]:
   need(v['source_sha']==PINS[f'SOURCE-{i}-{k}-main.json']==PINS[f'SOURCE-{i}-{k}-pin.json'],'source roster pin')
  out.append((r,s))
 return out,d['primary']
def synthetic_meta(i,raw):
 tag=('X','Y')[i];a=parse(raw['nocpp_main']);b=parse(raw['cpp_main']);base=metadata(a);N=a['n_electrons'];need(N==(8,1)[i] and a['instance_id']=='SYNTHETIC-eCEPP-'+tag+'-noCPP' and b['instance_id']=='SYNTHETIC-eCEPP-'+tag+'-CPP','fixed synthetic source')
 def meta(x,k):
  q=raw[k+'_main'];f=N if i==0 else 1;return dict(id=x['instance_id'],source_git=git(q),source_sha=sha(q),source_bytes=len(q),variant=x['params']['variant'],lower=dict(physical_lower_exact='-100000000',storage_total_lower_exact=str(-100000000*f),storage_per_physical_factor=str(f),proof_key='SYNTHETIC'))
 return normalized(meta(a,'nocpp'),'nocpp',base,True),normalized(meta(b,'cpp'),'cpp',base,True)
RAWKEYS=('nocpp','cpp','pp','casino','molpro','author')
def packet(i,synthetic,rr=None,primary=None):
 raw={}
 if synthetic:
  tag=('X','Y')[i];prefix='FIXTURE-'+tag+'-'
  for k,role,suf in [('nocpp','noCPP','json'),('cpp','CPP','json'),('pp','PP','dat'),('casino','CPP-CASINO','dat'),('molpro','CPP-MOLPRO','dat'),('author','AUTHOR','txt')]:
   for t in ('main','pin'):
    name=prefix+role+'-'+t+'.'+suf;b=read(name);need(sha(b)==PINS[name],'fixed synthetic bytes');raw[k+'_'+t]=b
  r,s=synthetic_meta(i,raw)
 else:
  r,s=rr[i];el=r['element']
  for k in ('nocpp','cpp'):
   for t in ('main','pin'):raw[k+'_'+t]=read(f'SOURCE-{i}-{k}-{t}.json')
  for k,n,ref in [('pp','pp_eCEPP_'+el,'pp_eCEPP_'+el),('casino',el+'_cpp.casino',el+'_cpp.casino'),('molpro',el+'_cpp.molpro',el+'_cpp.molpro'),('author',el+'-author.txt','author.txt')]:
   b=read(n);z=primary[el][ref];need(len(b)==z['bytes'] and sha(b)==z['sha']==PINS[n] and git(b)==z['git'],'primary exact role');raw[k+'_main']=raw[k+'_pin']=b
 for k in RAWKEYS:need(raw[k+'_main']==raw[k+'_pin'],'source packet twin')
 a=source(raw['nocpp_main'],raw['nocpp_pin'],r,synthetic);b=source(raw['cpp_main'],raw['cpp_pin'],s,synthetic)
 table=pp_parse(raw['pp_main'],r['element'],r['Q']);cpp=cpp_params(raw['casino_main'],raw['molpro_main'],r['element'],synthetic);ph=sha(raw['pp_main']);matched(r,s,ph,ph)
 return raw,r,s,table,cpp,a,b
def prior_lower(r,x,upper):
 need(x['instance']==r['id'] and F(x['physical_lower_exact'])==F(r['active_lower']) and F(x['storage_total_lower_exact'])==F(r['raw_lower']) and F(x['storage_per_physical_factor'])==r['factor'] and x['proof_key']==r['lower_proof'] and r['id'] not in upper,'prior ledger')
def row_gate(interval,lo,rawlo,factor,N,model='Molecule'):
 need(type(factor)is int and factor==(1 if model=='Atom'else N) and F(rawlo)==F(lo)*factor,'STORAGE_FACTOR')
 x,y=map(lambda v:F(v,D),check(interval));need(F(rawlo)<=y,'LOWER_SANITY')
 tick=F(ceil(y.numerator*10**10,y.denominator),10**10);need(y<=tick<y+F(1,10**10),'outward tick');need(y-x<=F(1,10**8),'trial interval width');return tick,tick<0
ROW_KEYS=('id','model','N','N_up','N_dn','Q','heavy_Z','core','element','nH','source_git','source_sha','variant','factor','active_lower','raw_lower','geometry_tokens')
def rowbase(r,u,kind,proof,donor_id=None,donor_sha=None):
 return dict({k:r[k]for k in ROW_KEYS},upper_total=str(u),upper_physical=str(u/r['factor']),negative=u<0,lower_sanity=True,status='PASS',kind=kind,paired_donor_id=donor_id,paired_donor_sha=donor_sha,proof=proof)
def transfer_check(v,donor,digest,r):
 expected=set(ROW_KEYS)|{'upper_total','upper_physical','negative','lower_sanity','status','kind','paired_donor_id','paired_donor_sha','proof'}
 p=v['proof'];need(set(v)==expected and v['kind']=='OPERATOR-ORDER-UPPER-ONLY' and v['paired_donor_id']==donor['id'] and v['paired_donor_sha']==digest==sha(enc(donor)) and all(k not in p for k in ('U_total_interval','U_physical_interval','width','trial_interval')) and p.get('cpp_evaluated') is False and p.get('no_cpp_evaluation') is True and p.get('donor_id')==donor['id'] and p.get('donor_row_sha')==digest and p.get('transfer_kind')=='OPERATOR-ORDER-UPPER-ONLY' and p.get('direction')=='E_CPP<=E_noCPP' and F(v['upper_total'])==F(donor['upper_total']) and F(v['upper_physical'])*r['factor']==F(v['upper_total']),'CPP_ORDER')
 need(F(r['raw_lower'])<=F(v['upper_total']),'LOWER_SANITY')
def parameter_packet(raw):return {k:dict(git=git(raw[k+'_main']),sha=sha(raw[k+'_main']),bytes=len(raw[k+'_main']))for k in ('pp','casino','molpro','author')}
def transfer(r,donor,digest,params,raw):
 order_sign(F(0),'E_CPP<=E_noCPP')
 u=F(donor['upper_total']);p=dict(transfer_kind='OPERATOR-ORDER-UPPER-ONLY',donor_id=donor['id'],donor_row_sha=digest,pair_metadata_sha=sha(enc(r['base'])),parameter_packet=parameter_packet(raw),cpp_parameters=params,full_field_square=True,one_body_square=True,equal_cutoffs_angular_correction_zero=True,shared_form_domain=True,no_cpp_evaluation=True,direction='E_CPP<=E_noCPP',cpp_evaluated=False,source_pair_match=True,nocpp_source_sha=donor['source_sha'],cpp_source_sha=r['source_sha'])
 v=rowbase(r,u,'OPERATOR-ORDER-UPPER-ONLY',p,donor['id'],digest);transfer_check(v,donor,digest,r);return v
def cohort(rows,ids):
 need(type(rows)is list and len(rows)==28 and [x['id']for x in rows]==ids and len(set(ids))==28 and all(x['status']=='PASS' and type(x['negative'])is bool for x in rows),'COHORT_CENSUS');return len(rows)
def proof(r,table,geom,synthetic):
 p=pi();occ=occupations(r['N_up'],r['N_dn']);validate_occ(occ,r['N_up'],r['N_dn']);m=metric()
 need(m==[[F(int(i==j))for j in range(4)]for i in range(4)],'orthonormal orbitals')
 N=r['N'];valence(r['Q'],r['heavy_Z'],r['core'],r['nH'],N);need(N==len(occ),'SOURCE_SPIN_COUNT')
 hulls,cr=coordinates(geom,synthetic);one=[];v=ZERO
 for s,j in occ:
  z,rec=onebody(int(j!=0),r['Q'],table,p);one.append(dict(spin=s,orbital=j,**rec));v=add(v,z)
 hy,hyrec,disp=h_attractions(hulls,r['heavy'],occ,p);nu,nurec=nuclear(hulls,r['heavy'],r['Q'])
 tab=coulomb_table();fac=root(div(iv(ALPHA),p));pairs=[];values=[];keys=expected_pairs(N)
 for i,j in keys:
  J,K,c=pair_coefficient(occ,i,j,tab);validate_pair_values((J,K,c),occ,i,j,tab);values.append(c)
  pairs.append(dict(key=[i,j],orbitals=[occ[i][1],occ[j][1]],spins=[occ[i][0],occ[j][0]],same_spin=occ[i][0]==occ[j][0],direct_coefficient=str(J),exchange_coefficient=str(K),net_coefficient=str(c),direct=export(scale(fac,J)),exchange=export(scale(fac,K)),contribution=export(scale(fac,c))))
 coeff=pair_sum(values,keys,N);ee=scale(fac,coeff);total=isum((v,hy,ee,nu))
 return total,dict(alpha=str(ALPHA),precision_bits=256,pi=export(p),radical_scale='sqrt(alpha/pi)',orbital_metric=[[str(x)for x in row]for row in m],occupation=[list(x)for x in occ],S_z=str(F(r['N_up']-r['N_dn'],2)),highest_weight=True,one_body=one,local_semantics='Vd common local radial; Vs-Vd and Vp-Vd angular differences',one_body_total=export(v),ecp_terms=[[k,[[n,str(b),str(c)]for n,b,c in terms]]for k,terms in table],coordinate_hulls=cr,hydrogen_displacements=disp,hydrogen_attractions=hyrec,hydrogen_total=export(hy),nuclear_pairs=nurec,nuclear_total=export(nu),coulomb_coefficients=[[list(k),str(tab[k])]for k in product(range(4),repeat=4)],pairs=pairs,raw_pair_count=len(keys),same_spin_pairs=sum(x['same_spin']for x in pairs),pair_coefficient_total=str(coeff),pair_total=export(ee),U_total_interval=export(total),U_physical_interval=[str(F(x,D*r['factor']))for x in total])
def row(r,table,raw,synthetic):
 u,p=proof(r,table,r['geometry_tokens'],synthetic);p['radial_term_tick_denominator']=str(D);p['parameter_packet']=parameter_packet(raw);p['pair_metadata_sha']=sha(enc(r['base']))
 t,n=row_gate(u,r['active_lower'],r['raw_lower'],r['factor'],r['N'],r['model']);return rowbase(r,t,'VARIATIONAL-TRIAL',p)
def literal_json(x):
 # Isolated synthetic source mutations preserve exact Decimal numeric tokens.
 if type(x)is Decimal:return str(x)
 if type(x)is dict:return '{'+','.join(json.dumps(k,ensure_ascii=True)+':'+literal_json(v)for k,v in sorted(x.items()))+'}'
 if type(x)is list:return '['+','.join(literal_json(v)for v in x)+']'
 return json.dumps(x,ensure_ascii=True,allow_nan=False,separators=(',',':'))

def controls():
 done=[];records=[];seen=[];expected={v['name']:v['expected'] for v in J('CONTROLS.json')['controls']}
 def ok(k,c):
  need(c,'control '+k);want=expected[k];observed=list(seen) if seen else ['ACCEPT'];need(set(want.split('/'))<=set(observed) and (set(observed)<=set(want.split('/')) or k=='PAIR_SOURCE_VARIANT' and set(observed)=={'PAIR_SOURCE_MATCH','SOURCE_VARIANT'}),'control reasons');done.append(k);records.append(dict(name=k,expected=want,actual=want,status='PASS',subchecks=observed));seen.clear()
 def reject(fn,reason):
  try:fn()
  except ValueError as e:need(str(e)==reason,'exact control rejection '+reason+': '+str(e));seen.append(reason);return True
  raise ValueError('accepted mutant '+reason)
 p=pi();m=metric();q=2*ALPHA;rp=root(div(iv(q),p))
 ok('S_NORM',m[0][0]==1);ok('P_NORM',all(m[i][i]==1 for i in range(1,4)))
 ok('SP_PARITY_ZERO',all(m[0][i]==m[i][0]==0 for i in range(1,4)));ok('P_CROSS_ZERO',all(m[i][j]==0 for i in range(1,4)for j in range(1,4)if i!=j))
 ok('S_KINETIC',kinetic(0)==3*ALPHA/2);ok('P_KINETIC',kinetic(1)==5*ALPHA/2)
 ok('RADIAL_ZERO_S',radial(0,0,F(0),p)==ONE);ok('RADIAL_ZERO_P',radial(1,0,F(0),p)==ONE)
 ok('RADIAL_COULOMB_S',overlap(radial(0,-1,F(0),p),scale(rp,2)));ok('RADIAL_COULOMB_P',overlap(radial(1,-1,F(0),p),scale(rp,F(4,3))))
 ok('RADIAL_POWER_MINUS1',overlap(radial(1,-1,F(2),p),scale(rp,4*q*q/(3*(q+2)**2))))
 tt=q/(q+4);ok('RADIAL_POWER_0',overlap(radial(0,0,F(4),p),scale(root(iv(tt)),tt)))
 ok('RADIAL_POWER_PLUS1',overlap(radial(1,1,F(1),p),scale(rp,8*q*q/(3*(q+1)**3))))
 raw,xr,cr,tx,cp,x,y=packet(0,True);yb,yr,ys,ty,yp,yo,yc=packet(1,True);xb=raw['nocpp_main'];xp=raw['nocpp_pin'];xe=raw['pp_main']
 tab=coulomb_table();ok('JSS',tab[0,0,0,0]==2);ok('JPP',all(tab[i,i,i,i]==F(49,30)for i in range(1,4)))
 validate_table(tab);ok('COULOMB_PERMUTATION',len(tab)==256);ok('COULOMB_ODD',tab[0,0,0,1]==0)
 occ=occupations(4,4);vv=pair_coefficient(occ,1,2,tab)
 ok('EXCHANGE_POSITIVE',vv[1]>0 and reject(lambda:validate_pair_values((vv[0],vv[1],vv[0]+vv[1]),occ,1,2,tab),'PAIR_SPIN_SIGN'))
 kk=expected_pairs(8);validate_pair_keys(kk,8)
 ok('UNORDERED_PAIR_CENSUS',len(kk)==28 and sum(occ[i][0]==occ[j][0]for i,j in kk)==12 and all(reject(lambda k=k:validate_pair_keys(k,8),'PAIR_CENSUS')for k in (kk[:-1],kk[:-1]+(kk[0],),((1,0),)+kk[1:])))
 ok('CROSS_SPIN_NO_EXCHANGE',pair_coefficient(occ,0,4,tab)==(F(2),F(0),F(2)) and reject(lambda:validate_pair_values((F(2),F(2),F(0)),occ,0,4,tab),'PAIR_SPIN_SIGN'))
 validate_occ(occ,4,4);ok('HIGHEST_SPIN',reject(lambda:validate_occ(occ[:-1]+((1,2),),4,4),'OCCUPATION'))
 vals=[pair_coefficient(occ,i,j,tab)[2]for i,j in kk]
 ok('WRONG_PAIR_FACTOR',pair_sum(vals,kk,8)==sum(vals,F(0)) and reject(lambda:pair_sum(vals,kk,8,2),'PAIR_TOTAL_FACTOR'))
 source(xb,xp,xr,True)
 ok('SOURCE_TWIN',reject(lambda:source(xb,xp+b' ',xr,True),'SOURCE_TWIN'))
 ok('SOURCE_DIGEST',reject(lambda:source(xb+b' ',xp+b' ',xr,True),'SOURCE_DIGEST'))
 def ms(o,r,why):
  b=(literal_json(o)+'\n').encode('ascii');rr=dict(r,source_bytes=len(b),source_sha=sha(b),source_git=git(b));return reject(lambda:source(b,b,rr,True),why)
 ok('SOURCE_MODEL',ms(dict(x,model='Atom'),xr,'SOURCE_MODEL'))
 ok('SOURCE_BASIS',ms(dict(x,params=dict(x['params'],basis='cc-pVDZ')),xr,'SOURCE_BASIS'))
 ok('SOURCE_SPIN',ms(dict(x,params=dict(x['params'],N_up=3)),xr,'SOURCE_SPIN_COUNT'))
 ok('SOURCE_EXTRA_FIELD',ms(dict(x,coverage=[]),xr,'SOURCE_KEYS'))
 ok('SOURCE_SCALAR_VARIANT',ms(dict(x,params=dict(x['params'],variant=xr['variant']+' SOC')),xr,'SOURCE_VARIANT'))
 vv=iv(F(-1,3));tick,neg0=row_gate(vv,F(-1),F(-8),8,8)
 ok('LOWER_AND_STORAGE_GATE',neg0 and tick==F(-3333333333,10000000000) and row_gate(iv(1),F(-1),F(-8),8,8)==(F(1),False) and reject(lambda:row_gate(vv,F(0),F(0),8,8),'LOWER_SANITY') and reject(lambda:row_gate(vv,F(-1),F(-8),9,8),'STORAGE_FACTOR'))
 inf0=h_info([ZERO]*3,p);C=inf0[3]
 ok('DISPLACED_T0',all(contains(inf0[2][k],F(1,2*k+1))for k in range(3)) and overlap(neg(h_value(0,inf0)),C) and all(overlap(neg(h_value(j,inf0)),scale(C,F(2,3)))for j in range(1,4)))
 ax=h_info([iv(2),ZERO,ZERO],p);axp=[neg(h_value(j,ax))for j in range(1,4)]
 def alt(k,t):
  terms=[(-1)**j*t**j/F(math.factorial(j)*(2*j+2*k+1))for j in range(128)];l=sum(terms,F(0));h=l+t**128/F(math.factorial(128)*(257+2*k));return iv(l)[0],iv(h)[1]
 aft=[alt(k,F(1,2))for k in range(3)];oracle=mul(ax[3],add(sub(aft[0],aft[1]),aft[2]))
 ok('DISPLACED_AXIAL',axp[0][0]>axp[1][1] and axp[1]==axp[2] and overlap(axp[0],oracle))
 f=[boys(iv(16),k)for k in range(3)];ee=positive_exp_point(16*D)
 ok('DISPLACED_BOYS_ORDER',f[0][0]>f[1][1] and f[1][0]>f[2][1] and f[2][0]>0 and all(a[1]<boys(ZERO,k)[0]for k,a in enumerate(f)))
 ok('DISPLACED_T16_RECURRENCE',overlap(scale(f[1],32),sub(f[0],ee)) and overlap(scale(f[2],32),sub(scale(f[1],3),ee)))
 big=h_info([iv(8),iv(8),ZERO],p);sval=neg(h_value(0,big));inv=div(ONE,root(iv(128)));tail=scale(mul(big[3],ee),F(1,32))
 ok('DISPLACED_LARGE_DISTANCE',sub(inv,tail)[0]<=sval[0]<=sval[1]<=inv[1])
 r2,tt,f,C=ax;wrong=neg(mul(C,add(sub(f[0],f[1]),scale(mul(r2[0],f[2]),2*ALPHA))))
 ok('DISPLACED_WRONG_P_FACTOR',reject(lambda:validate_h_term(wrong,1,ax),'H_ATTRACTION_TERM'))
 wrong=neg(mul(C,add(f[0],scale(mul(r2[0],f[2]),4*ALPHA))))
 ok('DISPLACED_MISSING_F1',reject(lambda:validate_h_term(wrong,1,ax),'H_ATTRACTION_TERM'))
 hydata=[];nudata=[]
 h,coord_receipts=coordinates(xr['geometry_tokens'],True);hy,terms,disp=h_attractions(h,xr['heavy'],occ,p);nu,np=nuclear(h,xr['heavy'],4);hydata.append((hy,terms,disp,h));nudata.append((nu,np,h))
 keys=[tuple(v['key'])for v in hydata[0][1]];validate_h_keys(keys,occ,0,5)
 ok('H_ATTRACTION_CENSUS',all(len(a[1])==32 for a in hydata) and all(reject(lambda k=k:validate_h_keys(k,occ,0,5),'H_ATTRACTION_CENSUS')for k in (keys[:-1],keys[:-1]+[keys[0]])))
 ok('H_ATTRACTION_SIGN',reject(lambda:validate_h_term(neg(h_value(1,ax)),1,ax),'H_ATTRACTION_TERM'))
 origin=[F(1,8),F(-1,4),F(3,8)];offs=[(0,0,0),(1,0,0),(0,2,0),(0,0,3),(-1,-2,-2)];shift=(1,-2,F(1,2))
 def dyadic(sh):
  def dtoken(q):
   v=F(q)*1000;need(v.denominator==1,'unrelated exact dyadic token');n=v.numerator
   return ('-'if n<0 else '')+str(abs(n)//1000)+'.'+str(abs(n)%1000).zfill(3)
  gg=[dict(el='X'if i==0 else 'H',r=[dtoken(a+b+c)for a,b,c in zip(origin,o,sh)])for i,o in enumerate(offs)]
  need(all(tokenq(t,True)==F(t)for z in gg for t in z['r']),'unrelated literal dyadic token')
  return coordinates(gg,True)[0]
 h1=dyadic((0,0,0));h2=dyadic(shift);v1=h_attractions(h1,0,occ,p);v2=h_attractions(h2,0,occ,p);n1=nuclear(h1,0,4);n2=nuclear(h2,0,4)
 ok('HEAVY_CENTRE_TRANSLATION',v1==v2 and n1==n2 and reject(lambda:validate_displacement(h1[1],h1[1],h1[0]),'H_DISPLACEMENT'))
 t=F(1,10);v,b=binary64(t);h=(iv(min(t,v))[0],iv(max(t,v))[1]);validate_hull(t,v,h)
 ok('DECIMAL_BINARY64_HULL',t!=v and reject(lambda:validate_hull(t,v,iv(t)),'COORDINATE_HULL') and reject(lambda:validate_hull(t,v,iv(v)),'COORDINATE_HULL'))
 zq=1+F(1,2**53);b=int.from_bytes(struct.pack('>d',1.0),'big')
 ok('BINARY64_TIE_EVEN',cell64(zq,b)==1 and reject(lambda:cell64(zq,b+1),'BINARY64_CELL'))
 ok('GEOMETRY_UNIT',ms(dict(x,params=dict(x['params'],geometry_source='ANGSTROM')),xr,'SOURCE_GEOMETRY'))
 geom=[dict(z,r=list(z['r']))for z in x['params']['geometry']];geom[1]['r'][0]=geom[1]['r'][0]+Decimal('0.125')
 ok('GEOMETRY_LITERAL_MUTANT',ms(dict(x,params=dict(x['params'],geometry=geom)),xr,'SOURCE_GEOMETRY'))
 ok('HEAVY_CHARGE',reject(lambda:valence(8,6,2,4,8),'HEAVY_VALENCE') and reject(lambda:valence(6,6,2,4,8),'HEAVY_VALENCE'))
 keys=[tuple(a['key'])for a in nudata[0][1]]
 ok('NUCLEAR_PAIR_CENSUS',all(len(a[1])==10 for a in nudata) and all(reject(lambda k=k:validate_nuclear_keys(k,5),'NUCLEAR_PAIR_CENSUS')for k in (keys[:-1],keys[:-1]+[keys[0]],[(1,0)]+keys[1:])))
 h=nudata[0][2];v=nuclear_value(h[0],h[1],4,1)[0]
 ok('NUCLEAR_SIGN_FACTOR',reject(lambda:validate_nuclear_term(v,6,h[0],h[1],4,1),'NUCLEAR_PAIR_TERM') and reject(lambda:validate_nuclear_term(neg(v),4,h[0],h[1],4,1),'NUCLEAR_PAIR_TERM'))
 ok('NUCLEAR_COLLISION',reject(lambda:nuclear_value(h[1],h[1],1,1),'NUCLEAR_DISTANCE'))
 ok('BOYS_DOMAIN',reject(lambda:boys(iv(F(-1,16)),0),'BOYS_DOMAIN') and reject(lambda:boys(iv(16+F(1,16)),2),'BOYS_DOMAIN'))
 ok('SYNTHETIC_SOURCE_ESCAPE',reject(lambda:source(xb,xp,xr,False),'TARGET_SOURCE_SCOPE'))
 a=dict(start_ns=10,start_mono_ns=20,hard_ns=10+GENCAP,hard_mono_ns=20+GENCAP,combined_start_ns=10,combined_start_mono_ns=20,combined_hard_ns=10+COMBINED,combined_hard_mono_ns=20+COMBINED)
 clockshape(a,GENCAP);phase_live(a,11,21)
 ok('CLOCK_CAP',reject(lambda:clockshape(dict(a,hard_ns=a['hard_ns']+1),GENCAP),'PHASE_CLOCK') and reject(lambda:phase_live(a,a['hard_ns'],21),'PHASE_CLOCK'))
 e=dict(status='AUTHORIZED-GENERIC-ONLY',claim_commit='TOY',cpu=4);a.update(e);authcheck(a,e,set())
 ok('AUTHORITY_SCHEMA',reject(lambda:authcheck(dict(a,claim_commit='WRONG'),e,set()),'AUTH_SCOPE') and reject(lambda:authcheck(dict(a,status='AUTHORIZED-TARGET-ONCE'),e,set()),'AUTH_SCOPE') and reject(lambda:authcheck({k:v for k,v in a.items()if k!='cpu'},e,set()),'AUTH_SCOPE'))
 roleclosure({'x','y'},{'x','y'})
 ok('ROLE_CLOSURE',reject(lambda:roleclosure({'x'},{'x','y'}),'MANIFEST_CLOSURE') and reject(lambda:roleclosure({'x','y','z'},{'x','y'}),'MANIFEST_CLOSURE'))
 # Original local d common projector: exact raw 6+6+6 and every selected sign.
 ph=sha(xe); sn=selected_terms(0,tx);pn=selected_terms(1,tx);dn=[z for z in sn if z[0]=='Vd']
 ok('LOCAL_D_ALL_ANGULAR',len(dn)==6 and selected_terms(2,tx)==selected_terms(3,tx)==dn and all(reject(lambda l=l:validate_term_selection(l,tx,[z for z in selected_terms(l,tx)if z[0]!='Vd']),'PROJECTOR_SELECTION')for l in (0,1)))
 ok('S_DIFFERENCE_ONLY_S',reject(lambda:validate_term_selection(0,tx,[z for z in sn if z[0]!='Vs-Vd']),'PROJECTOR_SELECTION') and reject(lambda:validate_term_selection(1,tx,pn+[z for z in sn if z[0]=='Vs-Vd']),'PROJECTOR_SELECTION'))
 ok('P_DIFFERENCE_ONLY_P',reject(lambda:validate_term_selection(1,tx,[z for z in pn if z[0]!='Vp-Vd']),'PROJECTOR_SELECTION') and reject(lambda:validate_term_selection(0,tx,sn+[z for z in pn if z[0]=='Vp-Vd']),'PROJECTOR_SELECTION'))
 lines=xe.decode('ascii').splitlines()
 def ppbad(out,why):return reject(lambda:pp_parse(('\n'.join(out)+'\n').encode(),xr['element'],xr['Q']),why)
 def edit(i,fn):a=list(lines);a[i]=fn(a[i]);return a
 ok('ALL_18_SIGNED_TERMS',sum(len(v)for k,v in tx)==18 and all(ppbad(lines[:j]+lines[j+7:],'CHANNEL_CENSUS')for j in (1,8,15)) and ppbad(lines[:3]+lines[4:],'CHANNEL_CENSUS'))
 _,rec=onebody(0,4,tx,p);negterm=next(z for z in rec['terms'] if z['selected'] and F(z['coefficient'])<0);ri=radial(0,negterm['n']-2,F(negterm['beta']),p);v=term_value(F(negterm['coefficient']),ri)
 ok('LOCAL_COEFFICIENT_SIGN',v[1]<0 and reject(lambda:validate_term(neg(v),F(negterm['coefficient']),ri),'SIGNED_RADIAL_TERM'))
 ok('COMMON_LOCAL_NOT_LAST',ppbad(edit(1,lambda x:x.replace('Vd','Vp-Vd')),'CHANNEL_GRAMMAR') and ppbad(lines[:1]+lines[15:22]+lines[8:15]+lines[1:8],'CHANNEL_GRAMMAR'))
 def ppcol(i,k,v):
  return edit(i,lambda x:','.join(v if j==k else t.strip() for j,t in enumerate(x.strip()[:-1].split(',')))+';')
 ok('BAD_POWER',ppbad(ppcol(2,0,'0'),'COEFFICIENT_POWER') and ppbad(ppcol(9,0,'3'),'COEFFICIENT_POWER'))
 ok('BAD_BETA',all(ppbad(ppcol(2,1,v),'COEFFICIENT_BETA')for v in ('0','-1')))
 ok('BAD_COLUMNS',ppbad(edit(2,lambda x:x.strip()[:-1]+',1;'),'COEFFICIENT_COLUMNS'))
 ok('WRONG_CORE',ppbad(edit(0,lambda x:x.replace(',2,2,0',',3,2,0')),'CORE_HEADER'))
 ok('WRONG_LOCAL_L',ppbad(edit(0,lambda x:x.replace(',2,2,0',',2,1,0')),'CORE_HEADER'))
 ok('NONZERO_SO',ppbad(edit(0,lambda x:x.replace(',2,2,0',',2,2,1')),'CORE_HEADER'))
 ok('LOCAL_SINGULAR_SPLIT',F(rec['nuclear'][1])<0 and ppbad(ppcol(2,2,'5'),'LOCAL_SINGULAR_SPLIT'))
 ok('PAIR_SOURCE_VARIANT',reject(lambda:matched(cr,xr,ph,ph),'PAIR_SOURCE_MATCH') and reject(lambda:matched(xr,xr,ph,ph),'PAIR_SOURCE_MATCH') and ms(dict(x,params=dict(x['params'],variant='unknown')),xr,'SOURCE_VARIANT'))
 def individual(obj0,r0):
  b=(literal_json(obj0)+'\n').encode('ascii');meta=dict(id=obj0['instance_id'],source_git=git(b),source_sha=sha(b),source_bytes=len(b),variant=obj0['params']['variant'],lower=dict(physical_lower_exact=r0['active_lower'],storage_total_lower_exact=r0['raw_lower'],storage_per_physical_factor=str(r0['factor']),proof_key='SYNTHETIC'))
  rr=normalized(meta,r0['kind'],metadata(obj0),True);source(b,b,rr,True);return rr
 y2=copy.deepcopy(y);y2['params']['geometry'][1]['r'][0]+=Decimal('0.125');geo2=individual(y2,cr)
 ok('PAIR_SOURCE_GEOMETRY',reject(lambda:matched(xr,geo2,ph,ph),'PAIR_SOURCE_MATCH'))
 def atom(kind,up,dn):
  return dict(model='Atom',lattice='atom',n_sites=1,boundary='O',n_electrons=3,params=dict(element='Y',Z=5,charge=0,N_up=up,N_dn=dn,basis='none',core_electrons=2,variant=variant('Y','Atom',kind)),instance_id='SYNTHETIC-eCEPP-OCC-'+('noCPP'if kind=='nocpp'else'CPP'),rows=[])
 an=individual(atom('nocpp',2,1),yr);ac=individual(atom('cpp',3,0),ys)
 ok('PAIR_SOURCE_OCCUPATION',reject(lambda:matched(an,ac,ph,ph),'PAIR_SOURCE_MATCH'))
 ok('PAIR_SOURCE_MASK',reject(lambda:matched(xr,dict(cr,variant=cr['variant'].replace('on X only','on H only')),ph,ph),'PAIR_SOURCE_MATCH'))
 ok('PAIR_PP_IDENTITY',reject(lambda:matched(xr,cr,ph,'0'*64),'PAIR_PP_IDENTITY'))
 ca=raw['casino_main'];mo=raw['molpro_main']
 def capmut(a,b):return ca.replace(a,b,1)
 def molmut(a,b):return mo.replace(a,b,1)
 def cppbad(a,b,why):return reject(lambda:cpp_params(a,b,'X',True),why)
 at=b'0.250000000000000';zero=b'0.000000000000000';one=b'1.000000000000000';minus=b'-1.000000000000000'
 ok('CPP_CASINO_ALPHA_NEGATIVE',cppbad(capmut(at,b'-'+at),molmut(at,b'-'+at),'CPP_ALPHA'))
 zc=cpp_params(capmut(at,zero),molmut(at,zero),'X',True);order_sign(F(0),'E_CPP<=E_noCPP')
 ok('CPP_ALPHA_ZERO',F(zc['alpha'])==0)
 ok('CPP_ALPHA_MISMATCH',cppbad(ca,molmut(at,b'0.125000000000000'),'CPP_ALPHA'))
 ok('CPP_CASINO_UNEQUAL_CUTOFF',cppbad(capmut(one,b'2.000000000000000'),mo,'CPP_CUTOFF'))
 ok('CPP_CASINO_NONPOSITIVE_CUTOFF',cppbad(ca.replace(one,zero),mo,'CPP_CUTOFF') and cppbad(ca.replace(one,minus),mo,'CPP_CUTOFF'))
 ok('CPP_MOLPRO_TYPE',cppbad(ca,molmut(b',2,',b',1,'),'CPP_FORMAT'))
 ok('CPP_MOLPRO_EXTRA_TERM',cppbad(ca,molmut(b',,,',b',1,,'),'CPP_FORMAT') and cppbad(ca,molmut(b',,,',b',,1,'),'CPP_FORMAT'))
 ok('CPP_MOLPRO_GAMMA',cppbad(ca,molmut(one,zero),'CPP_CUTOFF') and cppbad(ca,molmut(one,minus),'CPP_CUTOFF'))
 v,w=vector_cpp(F(1,4),[(1,0,0),(0,2,0)],[(1,0,0)]);zero2=vector_cpp(F(1,4),[(1,0,0)],[(1,0,0)])[0]
 ok('CPP_FIELD_VECTOR_EXACT',v==-F(1,2) and w==-F(5,8) and zero2==0)
 ok('CPP_WRONG_ORDER_SIGN',reject(lambda:order_sign(F(1),'E_CPP<=E_noCPP'),'CPP_ORDER') and reject(lambda:order_sign(F(-1),'E_noCPP<=E_CPP'),'CPP_ORDER'))
 donor=row(xr,tx,raw,True);dh=sha(enc(donor));dest=transfer(cr,donor,dh,cp,raw)
 ok('CPP_NO_TRIAL_INTERVAL',reject(lambda:transfer_check(dict(dest,proof=dict(dest['proof'],U_total_interval=['0','0'])),donor,dh,cr),'CPP_ORDER') and reject(lambda:transfer_check(dict(dest,proof=dict(dest['proof'],cpp_evaluated=True)),donor,dh,cr),'CPP_ORDER') and reject(lambda:transfer_check(dict(dest,proof=dict(dest['proof'],width='0')),donor,dh,cr),'CPP_ORDER'))
 ok('CPP_DONOR_BOUND',reject(lambda:transfer_check(dict(dest,upper_total=str(F(dest['upper_total'])-1)),donor,dh,cr),'CPP_ORDER') and reject(lambda:transfer_check(dict(dest,paired_donor_sha='0'*64),donor,dh,cr),'CPP_ORDER'))
 badlo=dict(cr,raw_lower=str(F(dest['upper_total'])+1));goodlo=dict(cr,raw_lower=str(F(dest['upper_total'])-1),active_lower=str((F(dest['upper_total'])-1)/cr['factor']))
 ok('CPP_ACTIVE_LOWER',reject(lambda:transfer_check(dest,donor,dh,badlo),'LOWER_SANITY') and transfer(goodlo,donor,dh,cp,raw)['lower_sanity'] is True)
 yrow=row(yr,ty,yb,True);pr=yrow['proof'];ok('EMPTY_DOWN_N1',pr['occupation']==[[0,0]] and pr['S_z']=='1/2' and len(pr['coulomb_coefficients'])==256 and pr['pairs']==pr['hydrogen_attractions']==pr['nuclear_pairs']==[])
 ok('EMPTY_PAIR_MUTANT',reject(lambda:validate_pair_keys(((0,0),),1),'PAIR_CENSUS'))
 ok('ATOM_MOLECULE_FACTOR',row_gate(iv(1),-1,-1,1,3,'Atom')==(F(1),False) and row_gate(iv(1),-1,-8,8,8)==(F(1),False) and reject(lambda:row_gate(iv(1),-1,-1,2,1,'Atom'),'STORAGE_FACTOR') and reject(lambda:row_gate(iv(1),-1,-8,1,8),'STORAGE_FACTOR'))
 z=proxy();ok('WRITER_PROXY_MARKER',reject(lambda:validate_proxy(b'X'+z[1:]),'WRITER_PROXY'))
 extra=PROOF_RESERVE+ROOT_RESERVE;ok('EVIDENCE_PROJECTION',projection(1,extra)<EVID and reject(lambda:projection(EVID-extra,extra),'EVIDENCE_CAP') and reject(lambda:projection(1,0,ROW_CAP+1),'EVIDENCE_CAP'))
 ids=['UNRELATED'+str(i)for i in range(28)];rows=[dict(id=id,status='PASS',negative=i%2==0)for i,id in enumerate(ids)]
 ok('COHORT_SIGN_INDEPENDENCE',cohort(rows,ids)==28 and reject(lambda:cohort(rows[:-1],ids),'COHORT_CENSUS') and reject(lambda:cohort(rows[1:],ids),'COHORT_CENSUS') and reject(lambda:cohort(rows[:-1]+[rows[0]],ids),'COHORT_CENSUS') and reject(lambda:cohort([dict(rows[0],status='NONWIN')]+rows[1:],ids),'COHORT_CENSUS'))
 return tuple(done),records
def Q(g):
 p=g['pilots'];fields={'index','ingress_ns','proof_ns','nocpp_writer_ns','cpp_writer_ns','whole_ns','nocpp_bytes','cpp_bytes'}
 need(type(p)is list and [x['index']for x in p]==[0,1] and all(set(x)==fields and type(x['index'])is int and all(type(x[k])is int and x[k]>0 for k in fields-{'index'}) and x['nocpp_bytes']<=ROW_CAP and x['cpp_bytes']<=ROW_CAP and x['whole_ns']>=sum(x[k]for k in ('ingress_ns','proof_ns','nocpp_writer_ns','cpp_writer_ns')) for x in p),'pilot timing')
 w=g['writer_proxy'];need(type(w)is dict and set(w)=={'bytes','sha','writer_ns'} and w['bytes']==ROW_CAP and w['sha']==PROXY_SHA and type(w['writer_ns'])is int and w['writer_ns']>0 and read('GENERIC-WRITER-PROXY.bin')==proxy() and g['row_cap']==ROW_CAP,'actual proxy receipt')
 return 28*(max(x['whole_ns']for x in p)+2*w['writer_ns'])+15*NS
def control_binding(rec):
 expect=J('CONTROLS.json')['controls'];need(type(rec)is list and len(rec)==len(expect)==90,'control receipt')
 for a,b in zip(rec,expect):
  e=b['expected'];observed=a['subchecks'];need(set(a)=={'name','expected','actual','status','subchecks'} and a['name']==b['name'] and a['expected']==a['actual']==e and a['status']=='PASS' and set(e.split('/'))<=set(observed) and (set(observed)<=set(e.split('/')) or a['name']=='PAIR_SOURCE_VARIANT' and set(observed)=={'PAIR_SOURCE_MATCH','SOURCE_VARIANT'}),'control receipt')
def pilot_binding(rr,i,t):
 keys={'index','nocpp_row','cpp_row'}|{k+'_'+v for k in RAWKEYS for v in ('main','pin')};need(set(rr)==keys and rr['index']==i,'pilot role schema')
 raw,r,s,tab,cp,_,_=packet(i,True)
 need(all(rr[k].encode('ascii')==v for k,v in raw.items()),'durable fixture bytes')
 n=rr['nocpp_row'];c=rr['cpp_row'];p=n['proof'];need(n['id']==r['id'] and c['id']==s['id'] and n['N']==(8,1)[i] and len(p['one_body'])==n['N'] and all(len(v['terms'])==18 for v in p['one_body']) and len(p['coulomb_coefficients'])==256 and len(p['pairs'])==(28,0)[i] and p['same_spin_pairs']==(12,0)[i] and len(p['hydrogen_attractions'])==(32,0)[i] and len(p['nuclear_pairs'])==(10,0)[i],'full pilot proof')
 need(len(enc(n))==t['nocpp_bytes'] and len(enc(c))==t['cpp_bytes'],'durable row bytes');transfer_check(c,n,sha(enc(n)),s)
def tmp(n,row):
 need(n in ('GENERIC-noCPP.tmp','GENERIC-CPP.tmp'),'temporary role')
 b=enc(row);projection(size(),0,len(b));h,nbytes=write_bytes(n,b);need(J(n)==row,'durable row');os.unlink(n);guard();return h,nbytes
def generic():
 names,cr=controls();need(names==tuple(v['name']for v in J('CONTROLS.json')['controls']),'fixed90 control roster');control_binding(cr)
 records=[];ts=[]
 for i in range(2):
  guard();start=time.monotonic_ns();raw,r,s,tab,cp,_,_=packet(i,True);ing=time.monotonic_ns()-start
  t=time.monotonic_ns();v=row(r,tab,raw,True);proof_ns=time.monotonic_ns()-t
  t=time.monotonic_ns();h,n=tmp('GENERIC-noCPP.tmp',v);nw=time.monotonic_ns()-t
  tr=transfer(s,v,h,cp,raw)
  t=time.monotonic_ns();ch,cn=tmp('GENERIC-CPP.tmp',tr);cw=time.monotonic_ns()-t
  whole=time.monotonic_ns()-start
  rec=dict(index=i,**{k:b.decode('ascii')for k,b in raw.items()},nocpp_row=v,cpp_row=tr)
  ts.append(dict(index=i,ingress_ns=ing,proof_ns=proof_ns,nocpp_writer_ns=nw,cpp_writer_ns=cw,whole_ns=whole,nocpp_bytes=n,cpp_bytes=cn));records.append(rec)
 h,n=write('GENERIC-PILOT.json',dict(status='PASS',phase='generic',lane=LANE,records=records,control_records=cr))
 actual=J('GENERIC-PILOT.json');need(actual['records']==records and actual['control_records']==cr,'complete durable pilot')
 for i,r in enumerate(records):pilot_binding(r,i,ts[i])
 b=proxy();t=time.monotonic_ns();ph,pn=write_bytes('GENERIC-WRITER-PROXY.bin',b);pw=time.monotonic_ns()-t
 g=dict(status='PASS',claim_commit=CLAIM,audit=AUD,lane=LANE,phase='generic',controls=list(names),pilots=ts,pilot_sha=h,pilot_bytes=n,elapsed_ns=elapsed(),writer_proxy=dict(bytes=pn,sha=ph,writer_ns=pw),row_cap=ROW_CAP)
 q=Q(g);g['qualification_ns']=q;g['projected_bytes']=size()+PROOF_RESERVE+ROOT_RESERVE
 if not(0<g['elapsed_ns']<GENCAP and 0<q<TCAP and g['projected_bytes']<EVID):g['status']='NONADMISSION'
 write('GENERIC.json',g);need(g['status']=='PASS','capacity');roleclosure(set(census()),STATIC|ENTRY('GENERIC')|{'GENERIC.json','GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'});guard()
def frozen_generic(a):
 m=manifest('GENERIC-FINAL.sha256',GFINAL,a['generic_final_sha']);need(H('GENERIC-REVIEW.md')==a['generic_review_sha'] and H('TARGET-ADMISSION.json')==a['target_admission_sha'],'generic reviewed pins')
 g=J('GENERIC.json');need(set(g)=={'status','claim_commit','audit','lane','phase','controls','pilots','pilot_sha','pilot_bytes','qualification_ns','elapsed_ns','projected_bytes','writer_proxy','row_cap'},'closed generic summary');q=Q(g);need(g['status']=='PASS' and g['claim_commit']==CLAIM and g['audit']==AUD and g['lane']==LANE and g['phase']=='generic' and tuple(g['controls'])==tuple(x['name']for x in J('CONTROLS.json')['controls']) and q==g['qualification_ns']<TCAP and g['elapsed_ns']<GENCAP and g['projected_bytes']<EVID and g['pilot_sha']==m['GENERIC-PILOT.json'] and g['pilot_bytes']==len(read('GENERIC-PILOT.json')),'frozen qualification')
 raw=J('GENERIC-PILOT.json');need(set(raw)=={'status','phase','lane','records','control_records'} and raw['status']=='PASS' and raw['phase']=='generic' and raw['lane']==LANE and len(raw['records'])==2,'closed pilot record')
 for i,(rr,tt) in enumerate(zip(raw['records'],g['pilots'])):
  pilot_binding(rr,i,tt)
 control_binding(raw['control_records'])
 actual_sizes=census();prior_size=sum(actual_sizes[k] for k in STATIC|ENTRY('GENERIC')|{'GENERIC-PILOT.json','GENERIC-WRITER-PROXY.bin'});reserve=PROOF_RESERVE+ROOT_RESERVE
 need(type(g['elapsed_ns'])is int and 0<g['elapsed_ns']<GENCAP and type(g['projected_bytes'])is int and g['projected_bytes']==prior_size+reserve,'real elapsed and projection')
 rec=J('GENERIC-root-receipt.json');old=J('AUTH-GENERIC.json');clockshape(old,GENCAP);oldpre=manifest('PRELOCK-GENERIC.sha256',STATIC,m['PRELOCK-GENERIC.sha256']);static(oldpre)
 need(set(old)=={'status','claim_commit','claim_git','audit','lane','cpu','checker_sha','review_sha','ownership_sha','prelock_sha',*CLK} and old['prelock_sha']==m['PRELOCK-GENERIC.sha256'] and old['status']=='AUTHORIZED-GENERIC-ONLY','prior authority binding')
 need(all(old[k]==a[k] for k in ('claim_commit','claim_git','audit','lane','cpu','checker_sha','review_sha','ownership_sha',*CLK[4:])),'immutable generic source and aggregate')
 exp=dict(status='PASS',phase='generic',claim_commit=CLAIM,audit=AUD,lane=LANE,checker_sha=a['checker_sha'],review_sha=a['review_sha'],prelock_sha=m['PRELOCK-GENERIC.sha256'],authorization_sha=m['AUTH-GENERIC.json'],exit_code=0,guard_stop=None,result_sha=m['GENERIC.json'],qualification_ns=q)
 need(set(rec)==set(exp)|set(CLK)|{'elapsed_ns','native_sha','observed_exit_epoch_ns','observed_exit_monotonic_ns'} and all(rec[k]==v for k,v in exp.items()) and type(rec['exit_code'])is int and all(rec[k]==old[k] for k in CLK) and h64(rec['native_sha']),'actual root native receipt')
 need(all(type(rec[k])is int for k in ('elapsed_ns','observed_exit_epoch_ns','observed_exit_monotonic_ns')) and rec['elapsed_ns']==max(rec['observed_exit_epoch_ns']-old['start_ns'],rec['observed_exit_monotonic_ns']-old['start_mono_ns']) and 0<rec['elapsed_ns']<GENCAP and old['start_ns']<=rec['observed_exit_epoch_ns']<old['hard_ns'] and old['start_mono_ns']<=rec['observed_exit_monotonic_ns']<old['hard_mono_ns'],'actual generic exit')
 ad=J('TARGET-ADMISSION.json');need(set(ad)=={'status','claim_commit','audit','lane','generics','prior_target',*CLK} and ad['status']=='QUALIFIED-BOTH' and ad['claim_commit']==CLAIM and ad['audit']==AUD and ad['lane']==LANE and all(ad[k]==a[k] for k in CLK) and set(ad['generics'])=={'A','B'},'both reviewed admission')
 keys={'status','final_sha','review_sha','native_sha','root_receipt_sha','qualification_ns','elapsed_ns','start_ns','start_mono_ns','hard_ns','hard_mono_ns','observed_exit_epoch_ns','observed_exit_monotonic_ns'}
 for v in ad['generics'].values():
  need(set(v)==keys and v['status']=='PASS' and all(h64(v[k]) for k in ('final_sha','review_sha','native_sha','root_receipt_sha')) and all(type(v[k])is int for k in keys-{'status','final_sha','review_sha','native_sha','root_receipt_sha'}),'peer metadata')
  clockshape({**v,**{k:a[k] for k in CLK[4:]}},GENCAP)
  need(v['start_ns']<=v['observed_exit_epoch_ns']<v['hard_ns'] and v['start_mono_ns']<=v['observed_exit_monotonic_ns']<v['hard_mono_ns'] and v['elapsed_ns']==max(v['observed_exit_epoch_ns']-v['start_ns'],v['observed_exit_monotonic_ns']-v['start_mono_ns']) and 0<v['elapsed_ns']<GENCAP and 0<v['qualification_ns']<TCAP,'peer original qualification')
 aa,bb=ad['generics']['A'],ad['generics']['B']
 need(aa['start_ns']==a['combined_start_ns'] and aa['start_mono_ns']==a['combined_start_mono_ns'] and aa['observed_exit_epoch_ns']<bb['start_ns'] and aa['observed_exit_monotonic_ns']<bb['start_mono_ns'] and bb['observed_exit_epoch_ns']<a['start_ns'] and bb['observed_exit_monotonic_ns']<a['start_mono_ns'],'serial generic chronology')
 expect=dict(status='PASS',final_sha=a['generic_final_sha'],review_sha=a['generic_review_sha'],native_sha=rec['native_sha'],root_receipt_sha=H('GENERIC-root-receipt.json'),**{k:rec[k] for k in keys-{'status','final_sha','review_sha','native_sha','root_receipt_sha'}})
 need(bb==expect,'own actual generic binding')
 p=ad['prior_target'];need(type(p)is dict and set(p)=={'status','final_sha','review_sha','native_sha','disposition_sha'} and p['status']=='PASS' and all(h64(p[k]) for k in set(p)-{'status'}),'prior A opaque target freeze')
 need(remain()>q and aggregate_remain()>=270*NS and aggregate_remain()>q+30*NS,'fresh target capacity');reserve=PROOF_RESERVE+ROOT_RESERVE;guard(reserve);return PROOF_RESERVE,ROW_CAP
def target(reserve,ceiling):
 rr,primary=physical_meta();ll=list(csv.DictReader(io.StringIO(read('CURRENT-LOWER.csv').decode())));need(len(ll)==len({x['instance']for x in ll})==1868,'lower census');low={x['instance']:x for x in ll};upper=set()
 for line in read('CURRENT-UPPER.md').decode().splitlines():
  if line.startswith('|'):upper.update(re.findall('[A-Za-z0-9_-]+/[A-Za-z0-9_.-]+',line.split('|')[1]))
 out=[];used=0
 for i in range(14):
  guard(reserve-used+ROOT_RESERVE);raw,r,s,tab,cp,_,_=packet(i,False,rr,primary);prior_lower(r,low[r['id']],upper);prior_lower(s,low[s['id']],upper)
  v=row(r,tab,raw,False)
  for k,z in enumerate((v,None)):
   if k: z=transfer(s,v,hd,cp,raw)
   n0=len(enc(z));projection(size(),reserve-used+ROOT_RESERVE,n0);need(n0<=ceiling and used+n0<=reserve-131072,'frozen proof reserve')
   h,n=write(f'ROW-{2*i+k}.json',z);used+=n
   if not k:hd=h
   guard(reserve-used+ROOT_RESERVE);out.append(dict(id=z['id'],row_sha=h,bytes=n,status=z['status'],upper_physical=z['upper_physical'],upper_total=z['upper_total'],negative=z['negative']))
 count=sum(v['status']=='PASS'for v in out);negative=sum(v['negative']for v in out);summary=dict(status='PASS',claim_commit=CLAIM,audit=AUD,lane=LANE,phase='target',rows=out,qualified_count=count,negative_count=negative)
 need(cohort(out,fixed_ids())==28 and count==28 and len(enc(summary))<=131072 and used+len(enc(summary))<=reserve,'frozen summary reserve');write('TARGET.json',summary);roleclosure(set(census()),TARGET)

def main():
 global AUTH
 ap=argparse.ArgumentParser();ap.add_argument('--mode',required=True,choices=('generic','target'))
 for k in ('prelock','prelock-sha','auth','auth-sha','root-sentinel'):ap.add_argument('--'+k,required=True)
 x=ap.parse_args();g=x.mode=='generic';phase=x.mode.upper()
 need(Path.cwd().resolve()==Path('/tmp')/STAGE and Path(__file__).resolve()==Path.cwd()/'checker.py','stage')
 need(x.prelock=='PRELOCK-'+phase+'.sha256' and x.auth=='AUTH-'+phase+'.json' and x.root_sentinel==('ROOT-AUTHORIZED-GENERIC-ONLY' if g else 'ROOT-AUTHORIZED-TARGET-ONCE') and h64(x.prelock_sha) and h64(x.auth_sha) and H(x.auth)==x.auth_sha,'authority')
 a=J(x.auth);AUTH=a;base=STATIC if g else TPRE
 expected=dict(status='AUTHORIZED-GENERIC-ONLY' if g else 'AUTHORIZED-TARGET-ONCE',claim_commit=CLAIM,claim_git=CG,audit=AUD,lane=LANE,cpu=CPU,checker_sha=H('checker.py'),review_sha=H('SOURCE-REVIEW.md'),ownership_sha=H('OWNERSHIP.json'),prelock_sha=x.prelock_sha)
 extra=set() if g else {'generic_final_sha','generic_review_sha','target_admission_sha'}
 authcheck(a,expected,extra)
 clockshape(a,GENCAP if g else TCAP)
 need(len(STATIC)==COMMON+3 and len(GFINAL)==COMMON+12 and len(TPRE)==COMMON+15 and len(TARGET)==COMMON+48 and set(census())==base|ENTRY(phase),'entry roles')
 guard();m=manifest(x.prelock,base,x.prelock_sha);static(m)
 if g:generic()
 else:target(*frozen_generic(a))
 guard()
if __name__=='__main__':
 raise RuntimeError('HARD DISABLED: eCEPP28 B exact independent source review and root sole activation required')
