engine\bin\ —— 随包自带的 Node.js
----------------------------------------------------------------
  node.exe   Node.js v22.23.4（约 84MB）。

存在意义：换电脑不用装 Node.js。jd_mat.py 启动内核时会优先用这个
随包的 node.exe，只有它不在时才会去找系统装的 Node。

所以：装了别的版本 Node 也不影响；但这个文件绝对不能删，
删了内核起不来，日志会写 "node/runner/entry missing"，不出线。
