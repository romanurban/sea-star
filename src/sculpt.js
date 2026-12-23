// Offline sculptor: smooth distance fields -> skinned meshes. Run: node sculpt.js
const SCALE=+process.env.SCALE||1,fs=require('fs'),zlib=require('zlib'),{sqrt,abs,min,max,sin,cos,PI,atan2,hypot,exp,floor}=Math;
const cl=(x,a,b)=>x<a?a:x>b?b:x,mix=(a,b,t)=>a+(b-a)*t,ss=(a,b,x)=>{x=cl((x-a)/(b-a),0,1);return x*x*(3-2*x)};
const smin=(a,b,k)=>{const h=max(k-abs(a-b),0)/k;return min(a,b)-h*h*k*.25},smax=(a,b,k)=>-smin(-a,-b,k);
const ell=(x,y,z,a,b,c)=>{const k=sqrt(x*x/(a*a)+y*y/(b*b)+z*z/(c*c)),q=sqrt(x*x/(a*a*a*a)+y*y/(b*b*b*b)+z*z/(c*c*c*c));return q<1e-6?-min(a,b,c):k*(k-1)/q};
const rc=(x,y,z,A,B,r,s)=>{const bx=B[0]-A[0],by=B[1]-A[1],bz=B[2]-A[2],px=x-A[0],py=y-A[1],pz=z-A[2],h=cl((px*bx+py*by+pz*bz)/(bx*bx+by*by+bz*bz),0,1);return hypot(px-bx*h,py-by*h,pz-bz*h)-mix(r,s,h)};
const rbx=(x,y,z,a,b,c,r)=>{const X=abs(x)-a+r,Y=abs(y)-b+r,Z=abs(z)-c+r;return hypot(max(X,0),max(Y,0),max(Z,0))+min(max(X,Y,Z),0)-r};
const cylY=(x,y,z,r,h,e)=>{const a=hypot(x,z)-r+e,b=abs(y)-h+e;return min(max(a,b),0)+hypot(max(a,0),max(b,0))-e};
const hsh=n=>{const x=sin(n*127.1+3.7)*43758.5453;return x-floor(x)};
const hex=c=>[1,3,5].map(i=>Math.pow(parseInt(c.substr(i,2),16)/255,2.2));
// ---------- surface nets ----------
function mesh(f,b,h){const n=[0,1,2].map(i=>Math.ceil((b[i+3]-b[i])/h)+2),[nx,ny,nz]=n,G=new Float32Array(nx*ny*nz).fill(1),Q=6;
 for(let k=0;k<nz;k+=Q)for(let j=0;j<ny;j+=Q)for(let i=0;i<nx;i+=Q){const d=f(b[0]+(i+Q/2)*h,b[1]+(j+Q/2)*h,b[2]+(k+Q/2)*h);if(abs(d)>h*Q*1.55){if(d<0)for(let c=k;c<min(nz,k+Q);c++)for(let q=j;q<min(ny,j+Q);q++)G.fill(-1,(c*ny+q)*nx+i,(c*ny+q)*nx+min(nx,i+Q));continue}
  for(let c=k;c<min(nz,k+Q);c++)for(let q=j;q<min(ny,j+Q);q++)for(let a=i;a<min(nx,i+Q);a++)G[(c*ny+q)*nx+a]=f(b[0]+a*h,b[1]+q*h,b[2]+c*h)}
 const V=[],I=[],id=new Int32Array(nx*ny*nz).fill(-1),at=(i,j,k)=>G[(k*ny+j)*nx+i];
 const E=[[0,1],[0,2],[0,4],[1,3],[1,5],[2,3],[2,6],[3,7],[4,5],[4,6],[5,7],[6,7]];
 for(let k=0;k<nz-1;k++)for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){const g=[];let m=0;for(let c=0;c<8;c++){const v=at(i+(c&1),j+(c>>1&1),k+(c>>2));g.push(v);if(v<0)m|=1<<c}if(!m||m===255)continue;let X=0,Y=0,Z=0,N=0;for(const[a,q]of E)if((g[a]<0)!==(g[q]<0)){const t=g[a]/(g[a]-g[q]);X+=mix(a&1,q&1,t);Y+=mix(a>>1&1,q>>1&1,t);Z+=mix(a>>2,q>>2,t);N++}id[(k*ny+j)*nx+i]=V.length/3;V.push(b[0]+(i+X/N)*h,b[1]+(j+Y/N)*h,b[2]+(k+Z/N)*h)}
 const I_=(i,j,k)=>id[(k*ny+j)*nx+i];const quad=(a,b,c,d,s)=>{if(min(a,b,c,d)<0)return;s?I.push(a,b,c,a,c,d):I.push(a,c,b,a,d,c)};
 for(let k=1;k<nz-1;k++)for(let j=1;j<ny-1;j++)for(let i=1;i<nx-1;i++){const s=at(i,j,k)<0;if(s!==at(i+1,j,k)<0)quad(I_(i,j-1,k-1),I_(i,j,k-1),I_(i,j,k),I_(i,j-1,k),s);if(s!==at(i,j+1,k)<0)quad(I_(i-1,j,k-1),I_(i-1,j,k),I_(i,j,k),I_(i,j,k-1),s);if(s!==at(i,j,k+1)<0)quad(I_(i-1,j-1,k),I_(i,j-1,k),I_(i,j,k),I_(i-1,j,k),s)}
 return{V,I}}
// ---------- anatomy ----------
const BN=['hips','spine','chest','head','ual','fal','hal','uar','far','har','thl','shl','ftl','thr','shr','ftr'];
function anatomy(o){const f=o.fem?1:0,fat=o.fat||0,sw=(f?.158:.188)*(o.w||1),lt=(f?.88:1)*(o.lt||1)*(1+fat*.25),hs=o.hs||1.13,Cy=o.cy||1.745;
 const SH=[sw,1.385,-.012],EL=[sw+.15,1.175,-.022],WR=[sw+.262,.985,.012],HP=[.088,.9,0],KN=[.098,.5,.012],AN=[.102,.09,-.018];
 const D=[WR[0]-EL[0],WR[1]-EL[1],WR[2]-EL[2]],dl=hypot(...D);D.forEach((_,i)=>D[i]/=dl);
 const tor=(x,y,z)=>{const X=abs(x);let d=ell(x,y-.93,z+.008,(f?.158:.148)*(1+fat*.35),.13,.122*(1+fat*.4));d=smin(d,ell(x,y-1.09,z,(f?.112:.138)*(1+fat*.5),.16,.094*(1+fat*.5)),.1);d=smin(d,ell(x,y-1.265,z+.006,(f?.138:.168)*(o.w||1),.17,.112),.09);
  d=smin(d,rc(X,y,z,[0,1.375,-.02],[sw-.028,1.378,-.014],.062,.056),.07);if(f&&!o.kid)d=smin(d,ell(X-.066,y-1.262,z-.082,.066,.068,.06),.05);if(fat>.3)d=smin(d,ell(x,y-1.07,z-.05,.2*fat+.04,.2,.19*fat+.02),.09);
  return smin(d,rc(x,y,z,[0,1.39,-.022],[0,1.58,.004],f?.05:.062,f?.046:.058),.05)};
 const arm=(x,y,z)=>{const X=abs(x);let d=rc(X,y,z,SH,EL,.056*lt,.043*lt);d=smin(d,rc(X,y,z,EL,WR,.044*lt,.03*lt),.03);return smin(d,ell(X-mix(SH[0],EL[0],.45),y-mix(SH[1],EL[1],.45),z-.006,.05*lt,.075,.05*lt),.04)};
 const leg=(x,y,z)=>{const X=abs(x);let d=rc(X,y,z,HP,KN,.088*lt,.057*lt);d=smin(d,rc(X,y,z,KN,AN,.056*lt,.037*lt),.03);return smin(d,ell(X-.1,y-.36,z+.022,.053*lt,.12,.056*lt),.04)};
 // hand frame: u along fingers, v front/back, w palm normal (towards body)
 const nW=[-D[1]*-1*0-.8,0,0];const pn=(()=>{let a=[D[1],-D[0],0],l=hypot(...a);return a.map(q=>q/l)})(),fr=[pn[1]*D[2]-pn[2]*D[1],pn[2]*D[0]-pn[0]*D[2],pn[0]*D[1]-pn[1]*D[0]],sg=fr[2]<0?-1:1;
 const hscale=o.kid?1.12:f?.92:1.06;
 const hand=(x,y,z)=>{const X=abs(x)-WR[0],Y=y-WR[1],Z=z-WR[2];const u=(X*D[0]+Y*D[1]+Z*D[2])/hscale,v=(X*fr[0]+Y*fr[1]+Z*fr[2])*sg/hscale,w=(X*pn[0]+Y*pn[1]+Z*pn[2])/hscale;
  let d=rc(u,v,w,[-.05,0,0],[.02,0,0],.031,.03);d=smin(d,rbx(u-.05,v,w,.045,.041,.02,.018),.025);
  const fl=[.07,.079,.074,.058];for(let i=0;i<4;i++){const V=.031-i*.0205,a=[.088-(i===3?.008:0),V,0],b=[a[0]+fl[i]*.5,V*1.08,.007],c=[a[0]+fl[i]*.93,V*1.05,.026];let q=min(rc(u,v,w,a,b,.0125,.0118),rc(u,v,w,b,c,.0118,.0098));d=smin(d,q,.008)}
  let t=min(rc(u,v,w,[.018,.03,.006],[.05,.06,.018],.018,.0145),rc(u,v,w,[.05,.06,.018],[.083,.068,.024],.0145,.0115));return smin(d,t,.016)*hscale};
 // head (local units)
 const jw=o.jaw||1,ns=o.nose||1,ch=o.cheek||0;
 const hd=(x,y,z)=>{const X=abs(x);let d=ell(x,y-.045,z+.018,.18,.198,.198);d=smin(d,ell(x,y+.085,z-.035,.132*jw,.145,.135),.075);d=smin(d,ell(x,y+.192,z-.1,.05*jw,.034,.042),.06);d=smin(d,ell(X-.088,y+.058,z-.112,.05+ch*.014,.045+ch*.014,.045+ch*.01),.055);
  d=smin(d,rc(X,y,z,[.02,.078,.172],[.108,.078,.138],.017,.016),.035);d=smax(d,-ell(X-.078,y-.018,z-.19,.05,.036,.042),.035);
  d=smin(d,rc(x,y,z,[0,.045,.166],[0,-.042,.2],.0135*ns,.021*ns),.028);d=smin(d,ell(x,y+.052,z-.208,.026*ns,.0225*ns,.0235*ns),.016);d=smin(d,ell(X-.0225*ns,y+.058,z-.19,.0145*ns,.013*ns,.018*ns),.012);d=smax(d,-ell(X-.0125*ns,y+.0735,z-.2,.0065*ns,.007,.009*ns),.007);
  d=smin(d,ell(x,y+.122,z-.15,.055,.038,.035),.035);
  const my=-.122+X*X*(o.smile||4.2);d=smin(d,rc(X,y,z,[0,-.1115,.187],[.038,-.1105,.166],.0095,.004),.009);d=smin(d,rc(X,y,z,[0,-.1345,.185],[.031,-.1245,.169],.0115,.005),.009);d=smax(d,-(hypot((y-my)*1.0,max(X-.05,0))-.0032+max(0,.14-z)),.007);
  let e=ell(X-.183,y+.004,z+.012,.02,.052,.034);e=smax(e,-ell(X-.206,y+.0,z-.004,.017,.034,.02),.012);e=smin(e,ell(X-.186,y+.046,z-.002,.014,.016,.014),.012);return smin(d,e,.014)};
 const fs_=o.face||(o.kid?.84:f?.94:1),LY=y=>{y=(y-Cy)/hs;return y<0?y/fs_:y};const H=(x,y,z)=>hd(x/hs,LY(y),(z-.012)/hs)*hs*(y<Cy?fs_*.5+.5:1);
 return{o,sw,lt,hs,Cy,SH,EL,WR,HP,KN,AN,D,tor,arm,leg,hand,hd,H,fs:fs_,L:(x,y,z)=>[x/hs,LY(y),(z-.012)/hs]}}
// ---------- hair ----------
const SC=(az,el,o)=>{const c=cos(el),d=[sin(az)*c,sin(el),cos(az)*c],k=1/sqrt((d[0]/.18)**2+(d[1]/.198)**2+(d[2]/.198)**2)+o;return[d[0]*k,d[1]*k+.045,d[2]*k-.018]};
function hair(st){const S=[],lock=(p0,r,s)=>{let p=p0;if(p0.length>2){p=[];const g=i=>p0[cl(i,0,p0.length-1)];for(let i=0;i<p0.length-1;i++)for(let q=0;q<2;q++){const t=q/2,a=g(i-1),b=g(i),c=g(i+1),d=g(i+2);p.push([0,1,2].map(j=>.5*(2*b[j]+(c[j]-a[j])*t+(2*a[j]-5*b[j]+4*c[j]-d[j])*t*t+(3*b[j]-a[j]-3*c[j]+d[j])*t*t*t)))}p.push(p0[p0.length-1])}for(let i=0;i<p.length-1;i++){const t=i/(p.length-1),u=(i+1)/(p.length-1),w=q=>mix(r,s,q*q);S.push([p[i],p[i+1],w(t),w(u)])}};
 const line=st.line??1,F0=['long','bob','pony','pig','bun'].includes(st.t)?.034:.008;const cap=(x,y,z)=>{const a=abs(atan2(x,z)),h=a<.75?mix(.128,.118,a/.75)+F0:a<1.25?mix(.118+F0,-.015,ss(.75,1.25,a)):mix(-.015,-.135,ss(1.35,2.4,a));return smax(ell(x,y-.045,z+.018,.186,.205,.206)-(st.capo||.004),h*line+(1-line)*.03-y,.012)};
 const N=st.n||30,J=(i,a)=>(hsh(i+st.seed)-.5)*a,seed=st.seed=st.seed||1;let grooves=1,useCap=1;
 if(st.t==='short')for(let i=0;i<N;i++){const a=(i/N)*2*PI-PI,fr=cos(a)>.35,az0=-.55+J(i,.3),L=[],V=fr?.032:.016,end=fr?.62+J(i+9,.16):abs(a)<2?.12:-.42;for(let k=0;k<=5;k++){const t=k/5,az=a+(fr?(1-t)*-.7+t*.35:J(i,.1)*t);L.push(SC(mix(az0*(1-t)+az*t,az,t),mix(1.25,end,Math.pow(t,1.15)),V*sin(PI*min(1,t*.75+.22))+J(i+k,.006)))}lock(L,.036,.013)}
 if(st.t==='messy')for(let i=0;i<34;i++){const a=(i/34)*2*PI-PI,fr=cos(a)>.3,L=[];const e=fr?.5+J(i,.22):abs(a)<2?-.02:-.5;for(let k=0;k<=4;k++){const t=k/4;L.push(SC(a+J(i,.5)*t,mix(1.2,e,t),.012+.028*t+J(i+k,.01)))}lock(L,.036,.008)}
 if(st.t==='slick')for(let i=0;i<22;i++){const x=(i/21-.5)*2,L=[];for(let k=0;k<=6;k++){const t=k/6,th=mix(.62,PI+.42,t),sx=x*1.25;const d=[sin(sx)*(.9),sin(th)*cos(sx),cos(th)*cos(sx)],m=1/sqrt((d[0]/.18)**2+(d[1]/.198)**2+(d[2]/.198)**2)+.008+.014*sin(PI*min(1,t*1.4));L.push([d[0]*m,d[1]*m+.045,d[2]*m-.018])}lock(L,.024,.015)}
 if(st.t==='long'||st.t==='bob'||st.t==='pony'||st.t==='pig'){const pt=st.part??.35,top=SC(pt,1.32,.012);
  for(const sd of[-1,1])for(let i=0;i<13;i++){const f=i/12,az=sd*mix(.42,3.05,f),L=[top];const bang=i<2;
   const e2=SC(az*(.85),.86,.014),e3=SC(sd*max(abs(az),.98),.36,.022),e4=SC(sd*max(abs(az),1.34),-.06,.02);L.push(e2,e3,e4);
   if(st.t==='long'){const n=6,wv=.026;for(let k=1;k<=n;k++){const t=k/n;L.push([e4[0]*(1+.12*t)+sin(k*1.7+i*.6)*wv*t+sd*.01,e4[1]-.47*t*(1-.12*f*0)+J(i,.03)*t,mix(e4[2],e4[2]*.75-.035+(f<.3?.085:0),t)+cos(k*1.7+i)*wv*.7*t])}lock(L,.031,.012);if(i%2)lock(L.map((p,k)=>k<3?p:[p[0]*1.07,p[1]+.02*k/9,p[2]*1.05+.012]),.02,.009)}
   else if(st.t==='bob'){for(let k=1;k<=4;k++){const t=k/4;L.push([e4[0]*(1+.14*sin(t*PI*.8)-.1*t*t),e4[1]-.2*t+J(i,.02)*t,e4[2]*(1-.02*t)+(f<.35?.05*t*t:0)])}lock(L,.033,.014)}
   else{const by=st.t==='pig'?[sd*.2,.03,-.06]:[0,.06,-.2];if(st.t==='pig'?f<1.1:1)lock([top,e2,SC(sd*max(abs(az),.9),.35,.014),by],.032,.024)}}
  const sw=st.sweep??1;for(let i=0;i<5;i++)lock([top,SC(pt-.3-i*.1,.98,.04),SC(-.15-i*.16,.7,.034),SC(-.62-i*.1,.42-i*.03,.028),SC(-1.02-i*.05,.16,.022)].map(q=>[q[0]*sw,q[1],q[2]]),.032,.012);
  if(st.t==='pony'){const L=[];for(let k=0;k<=6;k++){const t=k/6;L.push([sin(k)*.012,.08-.36*t*t+.03*sin(t*PI),-.21-.1*sin(t*PI*.8)])}for(let q=-1;q<=1;q++)lock(L.map(p=>[p[0]+q*.028,p[1],p[2]+abs(q)*.012]),.045,.014)}
  if(st.t==='pig')for(const s of[-1,1])for(let q=0;q<4;q++){const L=[];for(let k=0;k<=5;k++){const t=k/5;L.push([s*(.215+.075*sin(t*PI)+.0*t)+sin(q*1.6)*.026*sin(t*PI+.3),.03-.3*t,-.06+cos(q*1.6)*.03*sin(t*PI+.3)+.02*t])}lock(L,.036,.012)}}
 if(st.t==='bun'){for(let i=0;i<24;i++){const a=(i/24)*2*PI,fr=cos(a)>.2;const s=SC(a,fr?.6:cos(a)>-.5?.02:-.5,.004),m=SC(a*.9,.95,.02);lock([s,SC(a,fr?.85:.5,.014),m,[0,.225,-.1]],.022,.03)}for(let i=0;i<10;i++){const a=i/10*2*PI;lock([[sin(a)*.05,.225,-.11+cos(a)*.05],[sin(a+.6)*.085,.265,-.11+cos(a+.6)*.085],[sin(a+1.3)*.07,.305,-.11+cos(a+1.3)*.07],[sin(a+2)*.02,.325,-.11+cos(a+2)*.02]],.03,.022)}}
 if(st.t==='curly'){grooves=0;for(let i=0;i<150;i++){const e=Math.asin(1-2*(i+.5)/150),a=i*2.39996;const q=((a+PI)%(2*PI))-PI,A=abs(q);if(e<(A<.7?.55:A<1.3?.12:-.45))continue;const p=SC(q,e,.03+hsh(i)*.028);S.push([p,[p[0]*1.05+J(i,.02),p[1]+.012,p[2]*1.05],.03+hsh(i+5)*.012,.026])}}
 if(st.t==='bald'){useCap=0;for(const s of[-1,1])for(let i=0;i<8;i++){const az=s*mix(1.45,3.1,i/7);lock([SC(az,.3+J(i,.08),.0),SC(az+s*.05,.08,.012),SC(az+s*.1,-.18,.012),SC(az+s*.1,-.42,.002)],.026,.014)}}
 const B=S.map(s=>[(s[0][0]+s[1][0])/2,(s[0][1]+s[1][1])/2,(s[0][2]+s[1][2])/2,hypot(s[0][0]-s[1][0],s[0][1]-s[1][1],s[0][2]-s[1][2])/2+max(s[2],s[3])]);
 return(x,y,z)=>{if(st.clip!=null&&y-(z>0?st.clip+.02:st.clip)>.03)return y-st.clip-(z>0?.02:0);let d=useCap?cap(x,y,z):.5;for(let i=0;i<S.length;i++){const b=B[i],q=hypot(x-b[0],y-b[1],z-b[2])-b[3];if(q>d+.012&&q>0)continue;const s=S[i];d=smin(d,rc(x,y,z,s[0],s[1],s[2],s[3]),.011)}
  if(grooves&&abs(d)<.03){const a=atan2(x-.02,z+.02);d+=.0019*sin(a*58+y*16+3*sin(y*17))+(y<-.02?.0012*sin(x*210+z*160):0)}if(st.clip!=null)d=smax(d,y-st.clip-(z>0?.02:0),.012);return d}}
// ---------- wardrobe ----------
const along=(A,x,y,z)=>{const X=abs(x)-A.WR[0];return X*A.D[0]+(y-A.WR[1])*A.D[1]+(z-A.WR[2])*A.D[2]};
const folds=(A,x,y,z)=>{const u=along(A,x,y,z),X=abs(x),ar=X>A.sw+.02?1:0,e=exp(-(((u+.215)/.055)**2))*ar,w=exp(-(((y-1.06)/.07)**2))*(1-ar),c=exp(-(((u+.03)/.045)**2))*ar,pit=exp(-((X-A.sw+.02)**2+(y-1.3)**2)/.004);
 return .0062*e*sin(u*150+z*50+x*9)+.0045*w*sin(y*105+x*26+2.5*sin(z*22))+.0042*c*sin(u*170+z*30)+.005*pit*sin((X+y)*120)};
const tcut=(d,c)=>smax(d,c,.008);
const top_=(A,q={})=>{const off=q.off??.014,hem=q.hem??.88;if(!q.skirt&&hem<.9){const e=off-.02+(A.o.fat||0)*.055;q={...q,skirt:[.99,hem-.03,(A.o.fem?.146:.152)+e,(A.o.fem?.168:.164)+e,1.2,.003,5]}}const sl=q.sleeve??-.012,nk=q.neck??.072,fl=q.flare||0,op=q.open;return(x,y,z)=>{let t=A.tor(x,y,z),a=smax(A.arm(x,y,z)-(q.aoff||0),along(A,x,y,z)-sl+off*.0,.008);let d=smin(t,a,.045)-off;if(q.skirt){const s=q.skirt,yy=cl((s[0]-y)/(s[0]-s[1]),0,1),r=mix(s[2],s[3],yy**.85),th=atan2(x,z);let c=(hypot(x,z*(s[4]||1.25)+.006)-r-(s[5]||.006)*yy*sin(th*(s[6]||9)+sin(y*7)*.8))*.86;c=max(c,y-s[0]);c=smin(c,max(rc(abs(x),y,z,A.HP,[.099,.7,.004],.104*A.lt+.004,.092*A.lt)-.014,y-s[0]),.03);d=smin(d,c,.05)}
  d+=folds(A,x,y,z)*(q.fold??1);d=tcut(d,hem-y);d=smax(d,-rc(x,y,z,[0,1.44,.012],[0,1.75,.05],nk,nk*1.25),.012);if(op){const o=max(abs(x-(op[3]||0))-op[1]*max(0,y-op[0])-(op[2]||0),-z);d=smax(d,-o,.008)}if(q.slit&&z>0&&(!op||y<op[0]))d=max(d,.006-hypot(max(abs(x-.012)-.001,0),max(0,-d-.004)));return d}};
const cuffs=(A,off,w,sl=-.012)=>(x,y,z)=>{const u=along(A,x,y,z);return smax(A.arm(x,y,z)-off,max(u-sl,sl-w-u),.006)};
const pants_=(A,off=.02,w=.066,cut=.062)=>(x,y,z)=>{const X=abs(x);let d=smin(rc(X,y,z,A.HP,A.KN,.1*A.lt+.004,w+.012),rc(X,y,z,A.KN,[.103,.03,-.012],w+.012,w),.03);d=smin(d,A.tor(x,y,z)-off*.7,.04);const e=exp(-(((y-.12)/.07)**2)),k=exp(-(((y-.5)/.06)**2)),h=exp(-(((y-.86)/.05)**2));d+=.0065*e*sin(y*120+z*24+x*20)+.0045*k*sin(y*130+z*40)+.0045*h*sin(y*80+X*90);d=tcut(d,cut-y);return tcut(d,y-1.02)};
const shoe_=(A,q={})=>{const s=q.s||1;return(x,y,z)=>{const X=abs(x)-.104,t=z*.1;let d=ell(X-t*.5,y-.058,z+.03,.05*s,.052,.066);d=smin(d,ell(X-.008,y-.045,z-.088,.053*s,.04*(q.toe||1),.082),.05);if(!q.low)d=smin(d,rc(X,y,z,[0,.07,-.028],[0,q.boot||.12,-.024],.05,.05),.04);return smax(d,.014-y,.01)}};
const sole_=(A,q={})=>(x,y,z)=>{const X=abs(x)-.107;const w=mix(.05,.058,ss(-.06,.08,z)),q=cl(z,-.045,.112);return smax(hypot(X-.004,z-q)-w,max(y-.025,-.001-y),.006)};
const heel_=()=>(x,y,z)=>{const X=abs(x)-.104;return smax(ell(X,y-.03,z-.07,.042,.034,.1),.006-y,.006)};
// ---------- character assembly ----------
const OUT=[];const SK='#eab58f';
function make(name,o,build){const A=anatomy(o),L=[],acc=[],hl=(f)=>(x,y,z)=>{const q=A.L(x,y,z);return f(q[0],q[1],q[2])*A.hs};
 const skin=hex(o.skin||SK),red=o.dark?[.62,.2,.13]:[.86,.25,.2],lip=hex(o.lips||(o.dark?'#8f4238':'#c4685c')),hr=hex(o.hair||'#4a2f20');
 const add=(m,c,f,q={})=>L.push({m,c:typeof c==='string'?hex(c):c,f,h:q.h||.019,b:q.b||[-.62,-.02,-.36,.62,1.62,.42],w:q.w||'body',col:q.col});
 const HB=[-.29*A.hs,A.Cy-.3*A.hs,-.29*A.hs,.29*A.hs,A.Cy+.27*A.hs,.31*A.hs],BB=[-.45*A.hs,A.Cy-.62*A.hs,-.5*A.hs,.45*A.hs,A.Cy+.62*A.hs,.48*A.hs];
 const paint=(x,y,z)=>{const[a,b,c]=A.L(x,y,z),X=abs(a);let k=.36*exp(-((X-.098)**2/.0018+(b+.056)**2/.0013))*(c>0?1:0)+.3*exp(-((a*a+(b+.054)**2)/.0008))*(c>.15?1:0)+.3*ss(.165,.19,X)*(abs(b)<.07?1:0)+.14*exp(-((b+.19)**2/.0012))*(c>.05?1:0);if(o.blush)k*=o.blush;let q=skin.map((v,i)=>mix(v,red[i],cl(k,0,.7)));
  const lm=-.122+X*X*(o.smile||4.2),u=(b-lm),w=X/.045,lp=c>.13&&w<1?1-ss(.7,1,w):0,up=u>0?1-ss(.0125*(1-w*w*.6)+(X<.012?-.0015:0),.0165*(1-w*w*.55),u):1-ss(.0155*(1-w*w*.75),.0205*(1-w*w*.7),-u);q=q.map((v,i)=>mix(v,lip[i],lp*up*(o.lipA??.8)));if(c>.12&&X<.054&&abs(u)<.0065)q=q.map(v=>v*mix(.3,1,ss(.0008,.0065,abs(u))));
  const ey=exp(-((X-.078)**2/.0016+(b-.018)**2/.0009))*(c>.1?1:0);q=q.map((v,i)=>v*(1-[.1,.16,.15][i]*ey*(o.shadow||1)));if(o.stub&&c>0){const s=ss(-.055,-.1,b)*ss(-.02,.06,c)*.3;q=q.map((v,i)=>mix(v,hr[i]*.7+.05,s))}if(o.freck&&c>.1&&X<.15&&abs(b+.045)<.04){const s=hsh(floor(a*95)*13+floor(b*95)*71);if(s>.8)q=q.map((v,i)=>v*[.86,.7,.6][i])}return q};
 add('skin',skin,A.H,{h:.0079*A.hs/1.13,b:HB,w:'head',col:paint});
 const ctx={A,add,hl,HB,BB,hex,acc,o,paint,
  body:(q={})=>add('skin',skin,(x,y,z)=>{let d=smin(A.tor(x,y,z),A.arm(x,y,z),.045);if(q.leg)d=smin(d,A.leg(x,y,z),.04);d=max(d,y-1.6,abs(x)>A.sw+.06?-1:(q.y0??(q.leg?.05:1.2))-y);return d},{h:.0165}),
  neck:()=>add('skin',skin,(x,y,z)=>max(A.tor(x,y,z),1.3-y,y-1.6,abs(x)-.13),{h:.0165,b:[-.16,1.28,-.2,.16,1.62,.2]}),
  hands:()=>add('skin',skin,(x,y,z)=>A.hand(x,y,z),{h:.0108,b:[-.72,.68,-.14,.72,1.06,.2],col:(x,y,z)=>{const u=along(A,x,y,z);const k=.16*ss(.07,.09,u)*(1-ss(.1,.12,u))+.2*ss(.15,.18,u);return skin.map((v,i)=>mix(v,red[i],k))}}),
  hair:(st)=>add('hair',hr,hl(hair(st)),{h:.0132*A.hs/1.13,b:BB,w:st.hang?'hang':'head',col:(x,y,z)=>{const q=A.L(x,y,z),n=.5+.5*sin(atan2(q[0]-.02,q[2]+.02)*58+q[1]*16+3*sin(q[1]*17)),s=.78+.34*n;let c=hr;if(o.streak&&abs(q[0]-.045)<.022&&q[1]>.05)c=hex(o.streak);const t=st.tip?ss(0,-.4,q[1])*.35:0;return c.map(v=>mix(v*s,min(1,v*1.7+.05),t))}}),
  brows:(q={})=>add('hair',hex(q.c||o.brow||o.hair||'#4a2f20').map(v=>v*.82),hl((x,y,z)=>{const X=abs(x),a=q.a||0,t=cl((X-.03)/.095,0,1),cy=.082+(q.y||0)+.022*sin(t*PI*.72)-.012*t+a*(t-.4)*.05+(q.asym&&x>0?.01:0),w=(q.w||.0095)*mix(1.1,.45,t);return max(A.hd(x,y,z)-.0072-.0015*sin(X*260+y*200),(hypot(max(.03-X,0,X-.125),y-cy)-w)*.85,.05-z)}),{h:.0085,b:[HB[0],A.Cy+.03,.05,HB[3],A.Cy+.2,HB[5]],w:'head'}),
  headL:(m,c,f,q={})=>add(m,c,hl(f),{h:.0125*A.hs/1.13,b:BB,w:'head',...q})};
 build(ctx);
 // surface helpers for accessories
 const all=(x,y,z)=>{let d=9;for(const l of L){const b=l.b;if(x<b[0]-.05||y<b[1]-.05||z<b[2]-.05||x>b[3]+.05||y>b[4]+.05||z>b[5]+.05)continue;d=min(d,l.f(x,y,z))}return d};
 const zAt=(x,y)=>{let z=.42;for(let i=0;i<90;i++){const d=all(x,y,z);if(d<.0015)break;z-=max(.002,d*.6)}return z};
 for(const a of acc)if(a.z==null||a.dz!=null)a.p[2]=zAt(a.p[0],a.p[1])+(a.dz||0);
 // bones
 const J=[[0,.93,0],[0,1.08,0],[0,1.25,0],[0,1.5,0],A.SH,A.EL,A.WR,0,0,0,A.HP,A.KN,A.AN,0,0,0];for(const[i,j]of[[7,4],[8,5],[9,6],[13,10],[14,11],[15,12]])J[i]=[-J[j][0],J[j][1],J[j][2]];
 const seg=[[J[0],J[1]],[J[1],J[2]],[J[2],[0,1.42,0]],[[0,1.52,0],[0,1.9,0]],[J[4],J[5]],[J[5],J[6]],[J[6],[A.WR[0]+A.D[0]*.17,A.WR[1]+A.D[1]*.17,A.WR[2]+A.D[2]*.17]],0,0,0,[J[10],J[11]],[J[11],J[12]],[J[12],[J[12][0],.04,.12]],0,0,0],rad=[.15,.13,.15,.1,.05,.04,.04,0,0,0,.08,.05,.05];
 const ds=(i,x,y,z)=>rc(x,y,z,seg[i][0],seg[i][1],rad[i],rad[i]);
 const wt=(m,x,y,z)=>{if(m==='head')return[3,3,1];const q=A.L(x,y,z);if(m==='hang'){return[3,2,1-.75*ss(-.18,-.42,q[1])]}const X=abs(x),s=x<0?3:0;if(m==='skirt'&&y<.98&&X<A.sw+.13-(y>.8?.0:-.3)){const k=.55*ss(.98,.7,y)*ss(0,.05,X);return[0,10+s,1-k]}
  const c=[];for(const i of[0,1,2,3,4,5,6,10,11,12]){if(i>=4&&i<=6&&X<A.sw-.075)continue;if(i<3&&X>A.sw+.075)continue;if(i>=10&&y>1)continue;if(i===3&&y<1.44)continue;c.push([ds(i,X,y,z),i])}c.sort((a,b)=>a[0]-b[0]);const a=c[0],b=c[1]||c[0];const k=1/(1+exp(-(b[0]-a[0])/.0165)),f=i=>i>=4?i+s:i;return[f(a[1]),f(b[1]),b===a?1:k]};
 const lay=L.map(l=>{let{V,I}=mesh(l.f,l.b,l.h*(SCALE>1&&l.w!=='head'&&l.h>.0125?SCALE*1.22:SCALE));const n0=V.length/3,hid=new Uint8Array(n0),mp=new Int32Array(n0).fill(-1);for(let i=0;i<n0;i++)hid[i]=all(V[i*3],V[i*3+1],V[i*3+2])<-.0075?1:0;const I2=[],V2=[];for(let i=0;i<I.length;i+=3){if(hid[I[i]]&&hid[I[i+1]]&&hid[I[i+2]])continue;for(let j=0;j<3;j++){const k=I[i+j];if(mp[k]<0){mp[k]=V2.length/3;V2.push(V[k*3],V[k*3+1],V[k*3+2])}I2.push(mp[k])}}return{l,V:V2,I:I2,n:V2.length/3}}).filter(q=>q.n);
 // group layers by material
 const gr={};for(const q of lay)(gr[q.l.m]=gr[q.l.m]||[]).push(q);const meta={name,J,cy:A.Cy,hs:A.hs,o:{eye:o.eye||'#5a3a22',lash:!!o.fem,kid:!!o.kid,skin:o.skin||SK,h:o.h||1,look:o.lid??0},acc,g:[]};const bufs=[];let tot=0;
 for(const m in gr){const N=gr[m].reduce((a,q)=>a+q.n,0),P=new Int16Array(N*3),C=new Uint8Array(N*3),W=new Uint8Array(N*3),Ix=[];let k=0;for(const q of gr[m]){const f=q.l.f,b=k;for(let i=0;i<q.n;i++,k++){const x=q.V[i*3],y=q.V[i*3+1],z=q.V[i*3+2],e=.004;let nx=f(x+e,y,z)-f(x-e,y,z),ny=f(x,y+e,z)-f(x,y-e,z),nz=f(x,y,z+e)-f(x,y,z-e);const l=hypot(nx,ny,nz)||1;nx/=l;ny/=l;nz/=l;let ao=0;for(const s of[.018,.045,.1])ao+=cl(all(x+nx*s,y+ny*s,z+nz*s)/s,0,1);ao=mix(.42,1,Math.pow(ao/3,.8));let c=q.l.col?q.l.col(x,y,z):q.l.c;
    const w=wt(q.l.w,x,y,z);P[k*3]=x*6000;P[k*3+1]=y*6000;P[k*3+2]=z*6000;for(let j=0;j<3;j++)C[k*3+j]=cl(Math.pow(cl(c[j]*(m==='skin'?mix(1,ao,[.62,.85,.9][j]):ao),0,1),1/2.2)*255,0,255);W[k*3]=w[0];W[k*3+1]=w[1];W[k*3+2]=cl(w[2]*255,0,255)}for(const i of q.I)Ix.push(i+b)}
  const T=new Int32Array(Ix.length);let pr=0;for(let i=0;i<Ix.length;i++){T[i]=Ix[i]-pr;pr=Ix[i]}
  // delta-encode positions too
  const DP=new Int16Array(N*3);for(let i=N-1;i>=0;i--)for(let j=0;j<3;j++)DP[i*3+j]=P[i*3+j]-(i?P[i*3-3+j]:0);
  const sp=(b)=>{const u=new Uint8Array(b.buffer),s=b.BYTES_PER_ELEMENT,n=u.length/s,o=new Uint8Array(u.length);for(let j=0;j<s;j++)for(let i=0;i<n;i++)o[j*n+i]=u[i*s+j];return Buffer.from(o)};
  meta.g.push([m,N,Ix.length]);const pl=(a,q)=>{const o=Buffer.alloc(a.length),n=a.length/3;for(let j=0;j<3;j++){let v=0;for(let i=0;i<n;i++){const c=a[i*3+j]&q;o[j*n+i]=(c-v)&255;v=c}}return o};bufs.push(sp(DP),pl(C,252),pl(W,255),sp(T));tot+=N}
 OUT.push({meta,buf:Buffer.concat(bufs)});console.log(name,tot,'verts',lay.map(q=>q.l.m[0]+q.n).join(' '))}
module.exports={mesh,folds,make,OUT,abs,min,max,sin,cos,PI,atan2,hypot,exp,floor,cl,mix,ss,smin,smax,ell,rc,rbx,cylY,hsh,along,top_,cuffs,pants_,shoe_,sole_,heel_,tcut,save(p){let off=0;const M=OUT.map(o=>{const m=o.meta;m.off=off;off+=o.buf.length;return m});const h=Buffer.from(JSON.stringify(M)),n=Buffer.alloc(4);n.writeUInt32LE(h.length);const z=zlib.gzipSync(Buffer.concat([n,h,...OUT.map(o=>o.buf)]),{level:9});fs.writeFileSync(p,z.toString('base64'));console.log('KB',z.length*1.33/1024|0)}};
