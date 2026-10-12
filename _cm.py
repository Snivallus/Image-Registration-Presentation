import sys, subprocess
sys.stdout.reconfigure(encoding="utf-8")
msg1 = "全文不再引入归一化梯度的说法, 梯度法一律按未归一化梯度表述"
msg2 = ("论述中删去 1.7 节关于单位梯度向量的整段说明, 1.2 节的搜索方向示例改为负梯度, 2.2 节对 1999 的转述改为负梯度加固定步长, "
        "2.1 节那段改为直接说尺度不齐的后果, 2.3 小结里的表述同步. 2.6.1 的 仿射归一化 与 归一化后位移 属于原文的仿射处理, 不是优化里的梯度归一化, 只改用词以便区分. "
        "符号指南 2.6 那条注记同步改为负梯度. 归一化与未归一化两种写法在代码实现里都可以用, 由步长是否与梯度模长解耦决定, 论述不再涉及.")
r = subprocess.run(["git","add","-A"], check=True)
r = subprocess.run(["git","commit","-m",msg1,"-m",msg2], capture_output=True, text=True, encoding="utf-8")
print((r.stdout or "") + (r.stderr or ""))
