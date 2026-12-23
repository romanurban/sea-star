"""Builds ../index.html from the sources in this folder. Run: python3 build.py"""
import os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
R = lambda f: open(f, encoding="utf-8").read() + "\n"
js = ("(async()=>{const LOW=/low/.test(location.hash)||matchMedia('(pointer:coarse)').matches&&Math.min(screen.width,screen.height)<900;const PRE_TH="
      + R("thumbs.json") + ";await new Promise(r=>setTimeout(r,60));"
      + R("models.js") + R("bake.js") + R("people.js") + R("decor.js")
      + 'const tx_=i=>{const e=document.getElementById(i),t=e.textContent.trim();e.remove();return t};await loadCast(tx_("cast"));await loadProps(tx_("props"));\n'
      + R("world.js") + R("game.js").replace("/*TEST*/", "")
      + '})().catch(e=>{console.error(e);document.getElementById("ld").textContent="\u26a0\ufe0f "+e.message});')
s = R("shell.html").replace("<script src=",
    '<script type="text/plain" id="cast">' + R("cast_lo.b64") + '</script><script type="text/plain" id="props">' + R("props.b64") + "</script><script src=", 1)
s = s.replace("/*CODE*/", js)
open("../index.html", "w", encoding="utf-8").write(s)
print(len(s) // 1024, "KB")
