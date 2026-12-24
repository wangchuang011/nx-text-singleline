import NXOpen
import os

def log(msg):
    p = os.path.join(os.path.dirname(__file__), "..", "wt_singleline.log")
    try:
        with open(p, "a", encoding="utf-8") as f:
            f.write(str(msg) + "\n")
    except Exception:
        pass

def main():
    text = (
        "文本单线（内置矢量中轴内核）\n"
        "本插件把选中的 NX 封闭双线轮廓导出为 R12 DXF，调用插件内置的\n"
        "flo-mat / SAT 中轴内核计算中心线，再把结果导回 NX。\n"
        "不依赖字库、不依赖外部软件、不栅格化，输出为可直接用于刀路的单线曲线。\n"
        "注意：输入应为封闭的双线轮廓（文字外形与其内孔）；输出为中心线单线。"
    )
    try:
        NXOpen.Session.GetSession().UI.StatusLine.SetPrompt(text)
    except Exception:
        pass
    log(text)

if __name__ == "__main__":
    main()
