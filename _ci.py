import sys, subprocess
sys.stdout.reconfigure(encoding="utf-8")
msg1 = "第二章改为自足的叙述: 去掉全部论文标签与引用痕迹"
msg2 = ("正文不再出现论文编号、作者名、章节号与 原文/该文 这类指代, 两条路线与两个改进版本改称 路线一/路线二/改进一/改进二, 数值与结论直接陈述. "
        "涉及缺口的地方改为说明这一步要自己定或由本文档补出, 不再与外部文本对照; 三维界的空缺仍如实说明, 只是不再指向具体来源. "
        "顺带修掉两处行文问题: 2.5 节误用原文的参数名 \\mathcal I_A,\\mathcal I_B, 与全文记号冲突; 2.6 节的方法 A/B/C 改为 标准 FFD/软约束/硬约束. "
        "用户本轮引入的排版改动 (加粗标签独占一行、列表续行缩进、去掉小节编号约定的引用块) 一并收进本次提交.")
subprocess.run(["git","add","-A"], check=True)
r = subprocess.run(["git","commit","-m",msg1,"-m",msg2], capture_output=True, text=True, encoding="utf-8")
print((r.stdout or "") + (r.stderr or ""))
