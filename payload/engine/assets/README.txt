engine\assets\ —— 内核的算法与依赖
----------------------------------------------------------------
  mat_runner.js   主算法：SAT 中轴 + 去重/补点/过冲/焊接等后处理判据。
                  日志里的 FLO-MAT-RUNNER-v3.17 就是它自报的。
                  整套插件的技术核心，出问题改这里。
  medial_runner.js + jspoly.js   备用内核（jspoly 路线）用的，平时不执行。
  package\        flo-mat 5.0.7 离线依赖（MIT）。mat_runner.js 从
                  package\node\index.js 导入算法函数。
                  里面的 node_modules 有三千多个小文件，别删别改。
  flo-mat-5.0.7.tgz  上面那个库的原始压缩包，留档，运行不读。
