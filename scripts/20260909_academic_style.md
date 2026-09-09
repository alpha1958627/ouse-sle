# 2026-09-09 论文绘图样式模块

对应脚本：`academic_style_20260909.py`。

该文件固定本次论文复现图实际使用的 Matplotlib 设置：8 x 6 inch、20 pt、LaTeX 排版、无网格、黑红蓝色序和 600 dpi PNG。模块由当前绘图分析脚本直接导入，使 Git 仓库不再依赖本机 Codex skill 目录。

运行完整渲染自检：

```bash
python scripts/academic_style_20260909.py --check
```

环境需提供 Matplotlib、NumPy、LaTeX、`dvipng` 和 `dvips`。
