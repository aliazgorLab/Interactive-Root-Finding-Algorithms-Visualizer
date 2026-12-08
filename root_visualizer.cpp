// AI-generated study reference for the IIUC root-finding project.
// Build: g++ -std=c++17 -O2 root_visualizer.cpp -o roots
// Run ./roots --test for validation, or ./roots for the experiment menu.
// All numerical work is C++. The embedded browser viewer handles presentation.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using std::string;
using Fn = std::function<double(double)>;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();
using Error = std::runtime_error;

// Parse once into small callable functions. Powers associate to the right.
class Parser {
    string input;
    size_t pos = 0;
    void space() { while (std::isspace((unsigned char)input[pos])) ++pos; }
    bool take(char c) {
        space();
        if (input[pos] != c) return false;
        ++pos;
        return true;
    }
    void fail(const string& msg) const {
        throw Error(msg + " at character " + std::to_string(pos + 1));
    }
    Fn sum() {
        Fn a = product();
        while (true) {
            if (take('+')) { Fn b = product(); a = [a,b](double x){return a(x)+b(x);}; }
            else if (take('-')) { Fn b = product(); a = [a,b](double x){return a(x)-b(x);}; }
            else return a;
        }
    }
    Fn product() {
        Fn a = unary();
        while (true) {
            if (take('*')) { Fn b = unary(); a = [a,b](double x){return a(x)*b(x);}; }
            else if (take('/')) { Fn b = unary(); a = [a,b](double x){return a(x)/b(x);}; }
            else return a;
        }
    }
    Fn unary() {
        if (take('-')) { Fn a=unary(); return [a](double x){return -a(x);}; }
        if (take('+')) return unary();
        Fn a = atom();
        if (!take('^')) return a;
        Fn b = unary();
        return [a,b](double x){return std::pow(a(x),b(x));};
    }
    Fn atom() {
        if (take('(')) {
            Fn a=sum();
            if (!take(')')) fail("Expected )");
            return a;
        }
        space();
        if (std::isdigit((unsigned char)input[pos]) || input[pos]=='.') {
            const char* start=input.c_str()+pos;
            char* end=nullptr;
            double value=std::strtod(start,&end);
            if (start==end || !std::isfinite(value)) fail("Invalid number");
            pos+=end-start;
            return [value](double){return value;};
        }
        size_t start=pos;
        while (std::isalpha((unsigned char)input[pos])) ++pos;
        string name=input.substr(start,pos-start);
        if (name=="x") return [](double x){return x;};
        if (name=="pi") return [](double){return std::acos(-1.0);};
        if (name=="e") return [](double){return std::exp(1.0);};
        static const std::map<string,double(*)(double)> functions{
            {"sin",std::sin},{"cos",std::cos},{"tan",std::tan},{"exp",std::exp},
            {"log",std::log},{"ln",std::log},{"sqrt",std::sqrt},{"abs",std::fabs}
        };
        auto it=functions.find(name);
        if (it==functions.end() || !take('(')) fail("Expected a number, x, or supported function");
        Fn argument=sum();
        if (!take(')')) fail("Expected )");
        return [op=it->second,argument](double x){return op(argument(x));};
    }
public:
    explicit Parser(string s):input(std::move(s)) {}
    Fn parse() {
        if (input.size()>256) throw Error("Expression exceeds 256 characters");
        Fn f=sum();
        space();
        if (pos!=input.size()) fail("Unexpected input (use * for multiplication)");
        return f;
    }
};

const std::array<string,5> names{"Bisection","False position","Fixed point","Newton","Secant"};
struct Settings {
    string expression="x^2-2", map="(x+2/x)/2", derivative="";
    double a=1,b=2,absTol=1e-6,relTol=1e-6,resTol=1e-6;
    double left=-3,right=3,reference=missing;
    int limit=100;
};
struct Row {
    double x,fx,step,relative,bound,a,b,fa,fb,slope,truth;
};
struct Run {
    Settings s;
    int method;
    string status;
    int fCalls=0,gCalls=0,dCalls=0;
    double micros=0,order=missing;
    std::vector<Row> rows;
    std::vector<std::array<double,3>> curve;
};
double checked(double y) {
    if (std::isnan(y)) throw Error("Undefined value (check function domain)");
    if (!std::isfinite(y)) throw Error("Division by zero or overflow");
    return y;
}
bool opposite(double a,double b) {return std::signbit(a)!=std::signbit(b);}
Run solve(const Settings& s,int method) {
    Run r{s,method,"Iteration limit",0,0,0,0,missing,{},{}};
    Fn function=Parser(s.expression).parse();
    Fn map,derivative;
    if (method==2) map=Parser(s.map).parse();
    if (method==3 && !s.derivative.empty()) derivative=Parser(s.derivative).parse();
    auto f=[&](double x){++r.fCalls; return checked(function(checked(x)));};
    auto start=std::chrono::steady_clock::now();
    try {
        double a=s.a,b=s.b,fa=f(a),fb=missing;
        bool bracket=method<2;
        auto record=[&](double x,double fx,double prev,double bound,double slope) {
            double step=std::abs(x-prev);
            double relative=std::abs(x)>1e-15 ? step/std::abs(x) : missing;
            r.rows.push_back({x,fx,step,relative,bound,a,b,fa,fb,slope,std::abs(x-s.reference)});
        };
        bool done=false;
        auto initial=[&](double x,double fx) {
            if (std::abs(fx)>s.resTol) return;
            record(x,fx,missing,missing,missing);
            r.status="Initial value meets residual tolerance"; done=true;
        };
        if (bracket && !(a<b)) throw Error("Bracket requires a < b");
        initial(a,fa);
        if (!done && (bracket || method==4)) { fb=f(b); initial(b,fb); }
        if (!done && bracket && !opposite(fa,fb)) throw Error("Endpoints have the same sign");
        double prev=bracket ? missing : (method==4 ? b : a);
        int growing=0;
        for (int i=0; !done && i<s.limit; ++i) {
            double x=missing,slope=missing,bound=missing;
            if (method==0) {
                bound=b/2-a/2; x=a/2+b/2;
            } else if (method==1 || method==4) {
                double scale=std::max(std::abs(fa),std::abs(fb));
                double u=fa/scale,v=fb/scale;
                if (std::abs(v-u)<16*std::numeric_limits<double>::epsilon())
                    throw Error("Near-zero chord denominator");
                x=std::abs(fa)<std::abs(fb) ? a-(u/(v-u))*(b-a) : b-(v/(v-u))*(b-a);
            } else if (method==2) {
                ++r.gCalls; x=checked(map(a));
            } else {
                ++r.dCalls;
                if (derivative) slope=checked(derivative(a));
                else {
                    double h=std::cbrt(std::numeric_limits<double>::epsilon())*std::max(1.0,std::abs(a));
                    slope=checked((f(a+h)-f(a-h))/(2*h));
                }
                if (std::abs(slope)<=1e-14) throw Error("Near-zero derivative");
                x=a-fa/slope;
            }
            double fx=f(x);
            record(x,fx,prev,bound,slope);
            const Row& row=r.rows.back();
            if (std::abs(fx)<=s.resTol) {r.status="Residual tolerance met"; break;}
            if (method==0 && bound<=s.absTol) {
                r.status="Interval bound met IF continuous; residual tolerance unmet"; break;
            }
            if (x==prev) {r.status="Stagnation; residual tolerance unmet"; break;}
            if (method>=2 && (row.step<=s.absTol || row.relative<=s.relTol)) {
                r.status="Small step; residual tolerance unmet"; break;
            }
            size_t n=r.rows.size();
            if (method>=2 && n>=3 && std::abs(x-r.rows[n-3].x)<=1e-12*std::max(1.0,std::abs(x))) {
                r.status="Suspected two-cycle"; break;
            }
            if (n>=2 && std::abs(fx)>2*std::abs(r.rows[n-2].fx)) ++growing;
            else growing=0;
            if (method>=2 && growing>=6) {r.status="Suspected divergence"; break;}
            if (bracket) {
                if (opposite(fa,fx)) {b=x;fb=fx;} else {a=x;fa=fx;}
            } else if (method==4) {a=b;fa=fb;b=x;fb=fx;}
            else {a=x;fa=fx;}
            prev=x;
        }
    } catch (const Error& e) { r.status=e.what(); }
    r.micros=std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count();
    size_t n=r.rows.size();
    if (n>=3) {
        double a=r.rows[n-3].step,b=r.rows[n-2].step,c=r.rows[n-1].step;
        if (a>b && b>c && c>0 && std::abs(std::log(b/a))>1e-8)
            r.order=std::log(c/b)/std::log(b/a);
    }
    for (int i=0;i<=1000;++i) {
        double t=i/1000.0,x=(1-t)*s.left+t*s.right;
        r.curve.push_back({x,function(x),map ? map(x) : missing});
    }
    return r;
}
string num(double x) {
    if (!std::isfinite(x)) return "null";
    std::ostringstream out; out<<std::setprecision(17)<<x; return out.str();
}
string quote(const string& s) {
    std::ostringstream out; out<<'"';
    for (unsigned char c:s) {
        if (c=='"' || c=='\\') out<<'\\'<<c;
        else if (c<' ' || c=='<') out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c);
        else out<<c;
    }
    out<<'"'; return out.str();
}
template<class Range> void numbers(std::ostream& out,const Range& values) {
    out<<'['; bool first=true;
    for(double v:values) {if(!first) out<<','; out<<num(v);first=false;} out<<']';
}
void writeRun(std::ostream& out,const Run& r) {
    const Settings& s=r.s;
    out<<"{m:"<<r.method<<",name:"<<quote(names[r.method])<<",f:"<<quote(s.expression)
       <<",g:"<<quote(s.map)<<",d:"<<quote(s.derivative)<<",status:"<<quote(r.status)
       <<",params:";numbers(out,std::array<double,9>{s.a,s.b,s.absTol,s.relTol,s.resTol,double(s.limit),s.reference,s.left,s.right});
    out<<",stats:";numbers(out,std::array<double,5>{double(r.fCalls),double(r.gCalls),double(r.dCalls),r.micros,r.order});
    out<<",rows:[";
    for(size_t i=0;i<r.rows.size();++i) {
        auto v=r.rows[i]; if(i) out<<',';
        numbers(out,std::array<double,11>{v.x,v.fx,v.step,v.relative,v.bound,v.a,v.b,v.fa,v.fb,v.slope,v.truth});
    }
    out<<"],curve:[";
    for(size_t i=0;i<r.curve.size();++i) {if(i) out<<',';numbers(out,r.curve[i]);}
    out<<"]}";
}
void report(const std::vector<Run>& runs) {
    std::ofstream out("root_report.html");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out<<R"HTML(<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Root-finding laboratory</title><style>
body{font:16px system-ui;color:#18334a;background:#f4f7fa;max-width:1150px;margin:2rem auto;padding:0 1rem}
section,details{background:white;padding:1rem;margin:1rem 0;border:1px solid #d6dfe6;border-radius:8px}
button,select,input{font:inherit;margin:.25rem;padding:.3rem}button,select{cursor:pointer}
svg{width:100%;background:white;border:1px solid #ccd9df;touch-action:none}table{border-collapse:collapse;font:14px monospace}
td,th{padding:.45rem;border:1px solid #dae2e8;text-align:right;white-space:nowrap}th{background:#edf4f7}
.scroll{overflow:auto;max-height:23rem}h2{font-size:1.12rem}#legend{white-space:pre-wrap}</style>
<h1>Root-finding laboratory</h1><section><label>Experiment <select id="run"></select></label>
<p id="settings"></p><strong id="status"></strong></section>
<section><h2>Geometric construction</h2><label>Iteration <input id="step" type="range" min="0" value="0"></label>
<output id="position"></output><div><button id="start">Start</button><button id="pause">Pause</button>
<button id="resume">Resume</button><button id="stop">Stop</button><button id="next">Step</button>
<button id="reset">Reset view and step</button><label>Delay <input id="speed" type="number" min="30" max="5000" value="450"> ms</label></div>
<p>Scroll to zoom. Drag to pan. Blue shows f(x). Orange shows the current construction. Green marks the estimate.</p>
<svg id="graph" viewBox="0 0 900 360" aria-label="Function and current iteration"></svg><button id="saveGraph">Save geometry as SVG</button></section>
<section><h2>Compare recorded runs</h2><div class="scroll"><table id="summary"></table></div>
<p>Select a run above to inspect its geometry. Curves below compare runs with the same expression and reference setting. Check final roots before comparing rates.</p>
<label>Metric <select id="metric"><option>Approximation</option><option>Absolute step</option><option>Residual</option><option>Bracket width</option><option>True error</option></select></label>
<label><input type="checkbox" id="log">Log₁₀ scale (positive values only)</label>
<svg id="history" viewBox="0 0 900 360" aria-label="Convergence by iteration"></svg>
<p id="legend"></p><button id="saveHistory">Save comparison as SVG</button></section>
<section><h2>Iteration records</h2><div class="scroll"><table id="records"></table></div><button id="csv">Download run CSV</button></section>
<details open><summary>Method notes</summary><p id="notes"></p>
<p>Residual success means |f(x)| meets its tolerance. Initial guesses can already meet this test. A small open-method step without a small residual stops with a warning.
A bisection bound guarantees position accuracy only for a continuous function on a valid bracket. Sampling cannot certify continuity.
The observed order uses log(sₙ/sₙ₋₁)/log(sₙ₋₁/sₙ₋₂) for three decreasing positive step sizes. It is meaningful near a root in the asymptotic regime.
True error uses the optional user-supplied reference root. Timing measures solver execution only and varies between runs.</p>
<p>Applications include locating a break-even point, a circuit operating point, or an equilibrium temperature after expressing the model as f(x)=0.</p></details>
<script>const runs=[)HTML";
    for(size_t i=0;i<runs.size();++i) {if(i)out<<',';writeRun(out,runs[i]);}
    out<<R"HTML(];
const $=id=>document.getElementById(id), ns='http://www.w3.org/2000/svg';
const notes=[
'Bisection takes (a+b)/2 and keeps the half with opposite endpoint signs. It steadily halves the interval and requires continuity. Even-multiplicity roots may have no sign change.',
'False position intersects the chord between the endpoints with y=0, then retains a sign-changing interval. It preserves a continuous bracket but one endpoint can remain fixed for many iterations.',
'Fixed point applies x(next)=g(x). The orange cobweb alternates between g(x) and y=x. A suitable equivalent rearrangement with local |g′|<1 attracts nearby guesses. A poor choice can diverge.',
'Newton takes x(next)=x−f(x)/f′(x), the tangent intercept. Near a simple root it can converge quadratically. A flat derivative, repeated root or poor initial guess can slow or defeat it.',
'Secant takes x(next)=b−f(b)(b−a)/(f(b)−f(a)). It uses two previous points without a derivative. Nearly equal function values can make the update unreliable.'];
const fmt=v=>Number.isFinite(v)?Number(v.toPrecision(7)).toString():'N/A';
const active=()=>runs[Number($('run').value)], colors=['#176897','#ad5310','#167149','#79409c','#963d58'];
let timer=null,view,drag;
function node(svg,tag,attrs,text){const n=document.createElementNS(ns,tag);for(const k in attrs)n.setAttribute(k,attrs[k]);if(text!==undefined)n.textContent=text;svg.appendChild(n);return n;}
function bounds(vals){const a=vals.filter(Number.isFinite).sort((a,b)=>a-b);if(!a.length)return [-1,1];
let l=a[0],h=a[a.length-1],margin=(h-l)*.08||Math.max(1,Math.abs(l)*.1);return [l-margin,h+margin];}
function plot(id,v,xLabel,yLabel){
 const svg=$(id);svg.replaceChildren();const [l,h,b,t]=v,W=820,H=288;
 const X=x=>55+(x-l)/(h-l)*W,Y=y=>315-(y-b)/(t-b)*H;
 function line(x1,y1,x2,y2,c,d=''){node(svg,'line',{x1,y1,x2,y2,stroke:c,'stroke-width':1.7,'stroke-dasharray':d});}
 function label(x,y,s){node(svg,'text',{x,y,'font-size':12,fill:'#18334a'},s);}
 for(let i=0;i<=4;i++){let x=55+i*W/4,y=315-i*H/4;line(x,27,x,315,'#e5ebef');line(55,y,875,y,'#e5ebef');label(x-12,335,fmt(l+(h-l)*i/4));label(2,y,Number((b+(t-b)*i/4).toPrecision(3))+'');}
 label(445,354,xLabel);label(6,16,yLabel);
 if(l<=0&&h>=0)line(X(0),27,X(0),315,'#9cabb3');if(b<=0&&t>=0)line(55,Y(0),875,Y(0),'#9cabb3');
 return {seg:(x,y,u,w,c,d)=>{if([x,y,u,w].every(Number.isFinite))line(X(x),Y(y),X(u),Y(w),c,d);},
 dot:(x,y,c)=>{if([x,y].every(Number.isFinite))node(svg,'circle',{cx:X(x),cy:Y(y),r:4,fill:c});},
 path:(pairs,c,breakJumps=false)=>{let path='',last=null;for(const [x,y] of pairs){if(!Number.isFinite(y)){last=null;continue;}
 let gap=last===null||(breakJumps&&Math.abs(Y(y)-Y(last))>H);path+=(gap?'M':'L')+X(x)+' '+Y(y)+' ';last=y;}
 node(svg,'path',{d:path,fill:'none',stroke:c,'stroke-width':2});}};
}
function home(){const r=active(),ys=r.curve.flatMap(p=>r.m===2?[p[1],p[2],p[0]]:[p[1]]).filter(Number.isFinite).sort((a,b)=>a-b);
 const span=ys.length>80?ys.slice(Math.floor(ys.length*.02),Math.ceil(ys.length*.98)):ys;
 view=[r.params[7],r.params[8],...bounds([0,...span])];}
function geometry(){
 const r=active(),i=Number($('step').value),row=r.rows[i],p=plot('graph',view,'x','y'),orange='#bb590c';
 p.path(r.curve.map(v=>[v[0],v[1]]),'#176897',true);
 if(r.m===2){p.path(r.curve.map(v=>[v[0],v[2]]),'#7850a0',true);p.seg(view[0],view[0],view[1],view[1],'#777','5 4');}
 for(const x of (r.m<2||r.m===4?r.params.slice(0,2):[r.params[0]]))p.dot(x,0,'#555');
 $('position').textContent=row?(i+1)+' / '+r.rows.length:'No iterations';
 if(!row)return;const [x,fx,,,bound,a,b,fa,fb,slope]=row;
 if(r.m<2){for(const z of [a,b])p.seg(z,view[2],z,view[3],orange,'4 4');}
 if(r.m===1||r.m===4){p.seg(a,fa,b,fb,orange);p.seg(Math.abs(fa)<Math.abs(fb)?a:b,Math.abs(fa)<Math.abs(fb)?fa:fb,x,0,orange);}
 if(r.m===3)p.seg(a,fa,x,0,orange);
 if(r.m===2){for(let j=0;j<=i;j++){const q=r.rows[j],old=q[5];p.seg(old,j?old:0,old,q[0],orange);p.seg(old,q[0],q[0],q[0],orange);}}
 if(r.m===0)p.seg(x,0,x,fx,orange);for(const q of r.rows.slice(0,i))p.dot(q[0],0,'#aac1c9');p.dot(x,0,'#167149');}
function history(){
 const r=active(),m=$('metric').selectedIndex,log=$('log').checked,series=[];
 runs.forEach((other,id)=>{if(other.f!==r.f||other.params[6]!==r.params[6])return;
 const pts=other.rows.map((q,j)=>{let y=[q[0],q[2],Math.abs(q[1]),other.m<2?q[6]-q[5]:null,q[10]][m];if(log)y=y>0?Math.log10(y):null;return[j+1,y];});
 series.push({pts,id,name:other.name});});
 let ys=[],max=2;for(const s of series){max=Math.max(max,s.pts.length);for(const q of s.pts)ys.push(q[1]);}
 const p=plot('history',[1,max,...bounds(ys)],'Iteration', (log?'log10 ':'')+$('metric').value);
 $('legend').replaceChildren();for(const s of series){let c=colors[s.id%colors.length];p.path(s.pts,c);if(s.pts.length===1)p.dot(...s.pts[0],c);
 const span=document.createElement('span');span.style.color=c;span.textContent='  '+(s.id+1)+' '+s.name+'  ';$('legend').append(span);}}
function table(id,headers,rows){let el=$(id);el.replaceChildren();for(const [i,cells] of [headers,...rows].entries()){const tr=el.insertRow();for(const v of cells){const c=document.createElement(i?'td':'th');c.textContent=v;tr.append(c);}}}
const heads=['k','x','f(x)','|f(x)|','abs step','rel step','% step','bound','a / previous','b / second','f(a)','f(b)','slope','true error'];
function cells(r,q,i){return [i+1,q[0],q[1],Math.abs(q[1]),q[2],q[3],q[3]===null?null:100*q[3],q[4],q[5],r.m<2||r.m===4?q[6]:null,q[7],q[8],q[9],q[10]];}
function pause(){clearTimeout(timer);timer=null;}
function refresh(){pause();const r=active(),p=r.params;$('step').max=Math.max(0,r.rows.length-1);$('step').value=0;
 $('settings').textContent='f(x) = '+r.f+(r.m===2?'   g(x) = '+r.g:'')+(r.m===3?'   derivative: '+(r.d||'central difference'):'')+' | start '+p[0]+(r.m<2||r.m===4?', '+p[1]:'')+' | abs / rel / residual tolerances '+p.slice(2,5).join(' / ')+' | iteration limit '+p[5]+' | reference '+fmt(p[6]);
 $('status').textContent=r.status;$('notes').textContent=notes[r.m];home();geometry();history();table('records',heads,r.rows.map((q,i)=>cells(r,q,i).map(fmt)));}
function advance(){const s=$('step');if(+s.value>=+s.max)return false;s.value=+s.value+1;geometry();return true;}
function play(){pause();timer=setTimeout(()=>{if(advance())play();},Math.max(30,Math.min(5000,Number($('speed').value)||450)));}
function download(name,content,type){const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([content],{type}));a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);}
function saveSvg(id){const svg=$(id).cloneNode(true);svg.setAttribute('xmlns',ns);download(id+'.svg',new XMLSerializer().serializeToString(svg),'image/svg+xml');}
$('saveGraph').onclick=()=>saveSvg('graph');$('saveHistory').onclick=()=>saveSvg('history');
$('csv').onclick=()=>{const r=active();download('iterations.csv',[heads.join(','),...r.rows.map((q,i)=>cells(r,q,i).map(v=>v===null?'N/A':v).join(','))].join('\n'),'text/csv');};
runs.forEach((r,i)=>$('run').add(new Option((i+1)+'. '+r.name+' | '+r.f,i)));
table('summary',['Run','Method','Start(s)','Final x','Residual','True error','Records','f calls','g calls','d calls','Solver µs','Order','Status'],runs.map((r,i)=>{
 const q=r.rows.at(-1);return [i+1,r.name,(r.m<2||r.m===4?r.params.slice(0,2):[r.params[0]]).join(', '),fmt(q?.[0]),fmt(q?Math.abs(q[1]):null),fmt(q?.[10]),r.rows.length,...r.stats.map(fmt),r.status];}));
$('run').onchange=refresh;$('step').oninput=()=>{pause();geometry();};$('metric').onchange=history;$('log').onchange=history;
$('next').onclick=()=>{pause();advance();};$('pause').onclick=pause;$('resume').onclick=play;
$('start').onclick=()=>{$('step').value=0;geometry();play();};$('stop').onclick=()=>{pause();$('step').value=0;geometry();};$('reset').onclick=refresh;
const graph=$('graph');graph.onwheel=e=>{e.preventDefault();const z=e.deltaY>0?1.2:1/1.2;
 for(let j=0;j<4;j+=2){const mid=(view[j]+view[j+1])/2;view[j]=mid+(view[j]-mid)*z;view[j+1]=mid+(view[j+1]-mid)*z;}geometry();};
graph.onpointerdown=e=>{drag=[e.clientX,e.clientY];graph.setPointerCapture(e.pointerId);};
graph.onpointermove=e=>{if(!drag)return;const rect=graph.getBoundingClientRect(),dx=(drag[0]-e.clientX)/rect.width*(view[1]-view[0])*900/820,dy=(e.clientY-drag[1])/rect.height*(view[3]-view[2])*360/288;
 view=[view[0]+dx,view[1]+dx,view[2]+dy,view[3]+dy];drag=[e.clientX,e.clientY];geometry();};
graph.onpointerup=graph.onpointercancel=()=>drag=null;refresh();</script></html>)HTML";
}
string input(const string& label,const string& fallback) {
    std::cout<<label<<" ["<<fallback<<"]: ";
    string s;
    if(!std::getline(std::cin,s))throw Error("Input closed");
    return s.empty()?fallback:s;
}
double number(const string& s) {
    size_t used=0; double x=std::stod(s,&used);
    if(used!=s.size() || !std::isfinite(x))throw Error("Expected a finite number");
    return x;
}
double ask(const string& label,double fallback) {return number(input(label,num(fallback)));}
int integer(const string& label,int fallback,int low,int high) {
    double x=ask(label,fallback);
    if(x!=std::floor(x)||x<low||x>high)throw Error("Integer outside permitted range");
    return int(x);
}
void experiment(std::vector<Run>& history) {
    Settings s;
    int choice=integer("0 all, 1 bisection, 2 false position, 3 fixed point, 4 Newton, 5 secant",0,0,5);
    s.expression=input("f(x); use explicit *, ^, sin/cos/tan/exp/ln/sqrt/abs",s.expression);
    s.a=ask("Left endpoint or first guess",s.a);
    if(choice<3 || choice==5)s.b=ask("Right endpoint or second guess",s.b);
    if(choice==0||choice==3)s.map=input("Equivalent fixed point map g(x); default is for x^2-2",s.map);
    if(choice==0||choice==4)s.derivative=input("Derivative expression (blank uses a central difference)","");
    s.left=ask("Plot from",s.left);s.right=ask("Plot to",s.right);
    if(!(s.left<s.right))throw Error("Plot range must increase");
    s.absTol=ask("Absolute step tolerance",s.absTol);
    s.relTol=ask("Relative step tolerance",s.relTol);
    s.resTol=ask("Residual tolerance",s.resTol);
    if(std::min({s.absTol,s.relTol,s.resTol})<=0)throw Error("Tolerances must be positive");
    s.limit=integer("Maximum iterations (1 to 5000)",100,1,5000);
    string ref=input("Known reference root (optional)","");
    if(!ref.empty())s.reference=number(ref);
    std::vector<Run> batch;
    for(int m=0;m<5;++m)if(choice==0||choice==m+1)batch.push_back(solve(s,m));
    for(auto& r:batch){std::cout<<names[r.method]<<": "<<r.status<<"\n";history.push_back(std::move(r));}
    report(history);
    std::cout<<"Open root_report.html in your browser. Refresh after each new experiment.\n";
}
int tests() {
    int passed=0;
    auto expect=[&](bool ok,const string& what){
        if(!ok)throw Error("Test failed: "+what);
        ++passed; std::cout<<"PASS "<<what<<"\n";
    };
    Settings s;
    for(int m=0;m<5;++m) {
        auto r=solve(s,m);
        expect(!r.rows.empty()&&std::abs(r.rows.back().x-std::sqrt(2.0))<1e-6,names[m]+" on square root of two");
    }
    auto root=[&](string expr,int method,double a,double b,double target){
        Settings k;k.expression=expr;k.a=a;k.b=b;k.resTol=1e-10;k.absTol=1e-12;
        auto r=solve(k,method);expect(!r.rows.empty()&&std::abs(r.rows.back().x-target)<2e-5,expr);
    };
    root("x^3-x-2",0,1,2,1.5213797068);root("cos(x)-x",4,0,1,.7390851332);
    root("exp(-x)-x",3,0,1,.5671432904);root("ln(x)+x-2",1,1,2,1.557145599);
    root("(x-2)^2",3,3,4,2);root("x^3-6*x^2+11*x-6",0,.5,1.5,1);
    s.a=-1;s.b=1;s.expression="1/x";
    expect(solve(s,0).status.find("zero")!=string::npos,"Pole in bracket");
    s.expression="x^2+1";expect(solve(s,0).status.find("same sign")!=string::npos,"No sign change");
    s.a=0;s.expression="x^3-2*x+2";s.derivative="3*x^2-2";
    expect(solve(s,3).status=="Suspected two-cycle","Newton cycle");
    s.expression="x^2+1";s.derivative="2*x";expect(solve(s,3).status=="Near-zero derivative","Flat tangent");
    s.expression="x";expect(solve(s,0).rows.front().x==0,"Endpoint root");
    s.expression="x^2+1";s.a=-1;s.b=1;expect(solve(s,4).status=="Near-zero chord denominator","Equal secant values");
    s.expression="ln(x)";expect(solve(s,3).status.find("Undefined")!=string::npos,"Domain error");
    expect(Parser("-2^2+2^3^2").parse()(0)==508,"Operator precedence");
    bool rejected=false;try{Parser("x+;").parse();}catch(const Error&){rejected=true;}
    expect(rejected,"Syntax error");std::cout<<passed<<" checks passed\n";return 0;
}
int main(int argc,char** argv) {
    try {
        if(argc==2 && string(argv[1])=="--test")return tests();
        std::cout<<"Root-finding laboratory | double precision\n"
                 <<"Experiments in this session share root_report.html in the current directory.\n";
        std::vector<Run> history;
        do {
            try {experiment(history);}
            catch(const std::exception& e){if(!std::cin)break;std::cerr<<e.what()<<"\n";}
            if(!std::cin)break;
        } while(input("Add an experiment to this session? y/n","n")=="y");
    } catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
