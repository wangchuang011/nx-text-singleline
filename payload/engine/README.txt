engine\ —— 几何内核（把双线变单线的算法）
----------------------------------------------------------------
先看这一层的一堆 .dxf / .exe / .cpp / .dll：
    那些是早期实验留下的样品，当前运行一个都不会碰，可忽略。
    详见包根目录《包内文件说明.txt》第四节。

真正在用的：
  jd_mat.py              内核入口，主脚本调它
  jd_medial.py           轮廓分组 + 备用内核（半必需）
  jd_pipeline.py / jd_exact.py / jd_facet_engine.py /
  jd_centerline_engine.py  备用回退链，主内核失败才用
  assets\mat_runner.js   算法主体 + 全部后处理判据（技术核心）
  assets\package\        flo-mat 5.0.7 离线依赖，别删
  bin\node.exe           随包 Node 运行时，别删

出问题要改判据，基本就是改 assets\mat_runner.js。
改之前务必读《文本单线_原理与排错说明.txt》，别把短链当垃圾删。
