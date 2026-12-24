---
name: 抽线异常反馈
about: 反馈某个字/某段轮廓抽不全、多线、错位或插件报错
title: "[抽线异常] "
labels: bug
assignees: ''
---

## 现象描述

（哪个字、哪一笔出问题？缺线 / 多线 / 位置不对 / 报错？尽量说清具体笔画）

## 环境与版本

- NX 版本：
- 插件版本号（日志 `ENGINE_VERSION=...`）：
- 字体 / 字高（mm）：
- 轮廓来源（NX 文本生成 / 导入 DXF / 其他）：

## 日志关键行

请从 `%LOCALAPPDATA%\TextSingleLine\V3.22\wt_singleline.log` 复制以下行：

```text
ENGINE_VERSION=
SAMPLE closed=  open_skipped=
OPEN_RECOVERY:
DONE segments=
```

## 输入与对照

- 该字的输入轮廓 DXF（脚本每次运行会存 `last_input.dxf`，可作为附件上传）：
- 期望效果 / 文泰「变为单线」的结果（如有，请附截图或 DXF）：
- 实际结果截图：

## 已尝试的排查

- 是否运行过 `cd payload/diagnostics && python diagnose.py`？输出链数是多少：
- 是否重启过 NX 后重试：
