---
name: scikit-learn
description: >
  Use when applying machine learning methods to genomics data, including classification
  of samples by gene expression, clustering of co-expression modules, dimensionality
  reduction for population structure, and feature selection for key gene identification.
  Provides reproducible Pipeline + cross-validation workflows for aquatic biology research.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [scikit-learn, machine-learning, genomics, classification, clustering, python]
    related_skills: [polars, seaborn, matplotlib, pydeseq2, population-genetics]
---

# scikit-learn — Machine Learning for Genomics

## Overview

Scikit-learn 提供了一套完整的机器学习工具链，适用于基因组学中的样本分类、
基因聚类、群体结构降维和关键基因筛选。在水生生物基因组学中，典型应用包括：
基于基因表达谱的鱼类种群分类、水产养殖胁迫响应基因模块识别、环境样本聚类分析。

核心原则：
- **Pipeline 封装**：预处理 + 模型捆绑，避免数据泄露
- **交叉验证**：可重复的模型评估
- **先拆分后处理**：train/test split 必须在任何预处理之前（CRITICAL）

## When to Use

- 基于基因表达谱对样本进行分类（如不同鱼种、不同胁迫处理组）。
- 对基因进行共表达模块聚类（AgglomerativeClustering）。
- 使用 PCA 探索群体结构或样本关系。
- 使用递归特征消除（RFECV）筛选关键基因。
- 需要可重复的 Pipeline + 交叉验证工作流。

**不适用于：**
- 深度学习任务（如序列预测、图像识别）— 使用 PyTorch。
- 大规模单细胞数据分析（> 100k cells）— 使用 scanpy。
- 贝叶斯统计推断 — 使用 PyMC 或 Stan。

## Installation

```bash
pip install scikit-learn
```

推荐配合使用：
```bash
pip install polars        # 高效数据预处理
pip install matplotlib    # 结果可视化
pip install seaborn       # 统计图表
```

## Workflow

### CRITICAL: 先拆分，后处理

**任何预处理（标准化、特征选择、降维）都必须在 train/test split 之后进行。**
直接在全部数据上做预处理再拆分会导致数据泄露（data leakage），模型评估结果虚高。

```python
from sklearn.model_selection import train_test_split

# ✅ 正确：先拆分
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)
# 然后在 Pipeline 中处理训练集（fit_transform），测试集仅 transform

# ❌ 错误：先标准化再拆分
from sklearn.preprocessing import StandardScaler
X_scaled = StandardScaler().fit_transform(X)  # 数据泄露！
X_train, X_test = train_test_split(X_scaled)
```

### 1. 分类 — Random Forest 样本分类

基于基因表达谱对不同鱼类种群进行分类。

```python
import polars as pl
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split, cross_val_score, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import classification_report, confusion_matrix
import numpy as np

# 读取表达矩阵和样本标签（样本元数据文件，非数据总线）
expr_df = pl.read_csv("expression_matrix.csv")
sample_info = pl.read_csv("metadata.csv")

# 构建特征矩阵 X 和标签 y
# X: 样本 × 基因表达值（已 log2(FPKM+1) 转换；TMM 归一化 FPKM 或任意 log 尺度表达矩阵均可）
# set_index 使 gene_id 成为 pandas index，T 后得到 (n_samples, n_genes)
X = expr_df.to_pandas().set_index("gene_id").T.values
y = sample_info["population"].to_numpy()            # 种群标签
gene_names = expr_df["gene_id"].to_list()

# Step 1: 先拆分（CRITICAL — 防止数据泄露）
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

# Step 2: 构建 Pipeline（标准化 + 分类器）
pipe = Pipeline([
    ("scaler", StandardScaler()),                    # 仅在训练集上 fit
    ("rf", RandomForestClassifier(
        n_estimators=500,
        max_depth=None,
        min_samples_leaf=2,
        class_weight="balanced",                     # 处理类别不平衡
        random_state=42,
        n_jobs=-1
    ))
])

# Step 3: 交叉验证评估（在训练集上）
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
cv_scores = cross_val_score(pipe, X_train, y_train, cv=cv, scoring="accuracy")
print(f"CV Accuracy: {cv_scores.mean():.3f} ± {cv_scores.std():.3f}")

# Step 4: 训练并在测试集上评估
pipe.fit(X_train, y_train)
y_pred = pipe.predict(X_test)
print(classification_report(y_test, y_pred))
```

### 2. 聚类 — 基因共表达模块

使用层次聚类识别共表达基因模块。

```python
from sklearn.cluster import AgglomerativeClustering
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import silhouette_score
import polars as pl
import numpy as np

# 读取表达矩阵（行=基因，列=样本）
expr_df = pl.read_csv("expression_matrix.csv")
gene_ids = expr_df["gene_id"].to_list()
X = expr_df.drop("gene_id").to_pandas().values     # shape: (n_genes, n_samples)

# 筛选高变基因（方差 top 2000）
variances = np.var(X, axis=1)
top_idx = np.argsort(variances)[-2000:]
X_filtered = X[top_idx]
gene_ids_filtered = [gene_ids[i] for i in top_idx]

# 标准化（每个基因跨样本标准化）
scaler = StandardScaler()
X_scaled = scaler.fit_transform(X_filtered)

# 尝试不同聚类数，选择轮廓系数最高的
best_k, best_score = 0, -1
for k in range(3, 15):
    model = AgglomerativeClustering(
        n_clusters=k,
        linkage="ward",                 # Ward 方法最小化簇内方差
        metric="euclidean"
    )
    labels = model.fit_predict(X_scaled)
    score = silhouette_score(X_scaled, labels)
    if score > best_score:
        best_k, best_score = k, score
    print(f"k={k}: silhouette={score:.3f}")

print(f"\nBest k={best_k}, silhouette={best_score:.3f}")

# 最终聚类
final_model = AgglomerativeClustering(n_clusters=best_k, linkage="ward")
module_labels = final_model.fit_predict(X_scaled)

# 输出基因-模块映射
for module_id in range(best_k):
    genes_in_module = [
        gene_ids_filtered[i]
        for i in range(len(module_labels))
        if module_labels[i] == module_id
    ]
    print(f"Module {module_id}: {len(genes_in_module)} genes")
```

### 3. 降维 — PCA 群体结构分析

使用 PCA 探索样本间的群体结构和遗传关系。

```python
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import polars as pl
import matplotlib.pyplot as plt
import numpy as np

# 读取 SNP 基因型矩阵或表达矩阵
# 此处以表达矩阵为例（样本 × 基因）
expr_df = pl.read_csv("expression_matrix.csv")
sample_info = pl.read_csv("metadata.csv")

X = expr_df.to_pandas().set_index("gene_id").T.values    # shape: (n_samples, n_genes)
populations = sample_info["population"].to_list()

# 标准化
X_scaled = StandardScaler().fit_transform(X)

# PCA
pca = PCA(n_components=10, random_state=42)
X_pca = pca.fit_transform(X_scaled)

# 方差解释率
var_explained = pca.explained_variance_ratio_
cumulative_var = np.cumsum(var_explained)
print(f"PC1: {var_explained[0]:.1%}, PC2: {var_explained[1]:.1%}")
print(f"Cumulative (10 PCs): {cumulative_var[-1]:.1%}")

# 可视化 PC1 vs PC2
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# 左：PCA 散点图，按种群着色
unique_pops = list(set(populations))
colors = plt.cm.Set2(np.linspace(0, 1, len(unique_pops)))
for pop, color in zip(unique_pops, colors):
    mask = [p == pop for p in populations]
    ax1.scatter(X_pca[mask, 0], X_pca[mask, 1],
                c=[color], label=pop, s=50, alpha=0.7, edgecolors="white")
ax1.set_xlabel(f"PC1 ({var_explained[0]:.1%})")
ax1.set_ylabel(f"PC2 ({var_explained[1]:.1%})")
ax1.legend(frameon=False, title="Population")
ax1.set_title("Population Structure (PCA)")

# 右：碎石图（Scree Plot）
ax2.bar(range(1, 11), var_explained, color="#377EB8", alpha=0.7, label="Individual")
ax2.plot(range(1, 11), cumulative_var, "o-", color="#E41A1C", label="Cumulative")
ax2.axhline(0.8, ls="--", color="grey", lw=0.8, label="80% threshold")
ax2.set_xlabel("Principal Component")
ax2.set_ylabel("Variance Explained")
ax2.legend(frameon=False)
ax2.set_title("Scree Plot")

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig.tight_layout()
fig.savefig("pca_population_structure.pdf", bbox_inches="tight")
```

### 4. 特征选择 — RFECV 关键基因筛选

使用递归特征消除 + 交叉验证识别区分种群的关键基因。

```python
from sklearn.feature_selection import RFECV
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.model_selection import StratifiedKFold
import polars as pl
import matplotlib.pyplot as plt
import numpy as np

# 准备数据
expr_df = pl.read_csv("expression_matrix.csv")
sample_info = pl.read_csv("metadata.csv")
X = expr_df.drop("gene_id").to_pandas().T.values
y = sample_info["population"].to_numpy()
gene_names = expr_df["gene_id"].to_list()

# 先拆分
from sklearn.model_selection import train_test_split
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.2, random_state=42, stratify=y
)

# RFECV（在训练集上进行，避免数据泄露——Scaler 必须包在 Pipeline 内）
rf = RandomForestClassifier(
    n_estimators=300, random_state=42, n_jobs=-1, class_weight="balanced"
)
pipe = Pipeline([("scaler", StandardScaler()), ("rf", rf)])
selector = RFECV(
    estimator=pipe,
    step=10,                               # 每步移除 10 个特征
    cv=StratifiedKFold(5, shuffle=True, random_state=42),
    scoring="accuracy",
    min_features_to_select=5,
    n_jobs=-1
)
selector.fit(X_train, y_train)

# 最优特征数
optimal_n = selector.n_features_
print(f"Optimal number of features: {optimal_n}")

# 提取关键基因
selected_mask = selector.support_
selected_genes = [gene_names[i] for i in range(len(gene_names)) if selected_mask[i]]
print(f"Selected genes ({len(selected_genes)}):")
for g in selected_genes[:20]:
    print(f"  {g}")

# 绘制特征数 vs 交叉验证得分
cv_results = selector.cv_results_
n_features = cv_results["n_features"]
mean_scores = cv_results["mean_test_score"]
std_scores = cv_results["std_test_score"]

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(n_features, mean_scores, "o-", color="#377EB8")
ax.fill_between(
    n_features,
    mean_scores - std_scores, mean_scores + std_scores,
    alpha=0.2, color="#377EB8"
)
ax.axvline(optimal_n, ls="--", color="#E41A1C", label=f"Optimal: {optimal_n}")
ax.set_xlabel("Number of Features")
ax.set_ylabel("CV Accuracy")
ax.legend(frameon=False)
ax.set_title("RFECV Feature Selection")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
fig.savefig("rfecv_feature_selection.pdf", bbox_inches="tight")
```

### 5. 完整 Pipeline — 可重复工作流

将所有步骤封装为可重复的 Pipeline。

```python
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import GridSearchCV, StratifiedKFold

# 完整 Pipeline：标准化 → PCA 降维 → 随机森林分类
pipe = Pipeline([
    ("scaler", StandardScaler()),
    ("pca", PCA(random_state=42)),
    ("rf", RandomForestClassifier(
        random_state=42, class_weight="balanced", n_jobs=-1
    ))
])

# 超参数搜索
param_grid = {
    "pca__n_components": [10, 20, 50, 100],
    "rf__n_estimators": [200, 500],
    "rf__max_depth": [None, 10, 20],
    "rf__min_samples_leaf": [1, 2, 5],
}

cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
grid_search = GridSearchCV(
    pipe, param_grid,
    cv=cv, scoring="accuracy",
    n_jobs=-1, verbose=1
)
grid_search.fit(X_train, y_train)

print(f"Best params: {grid_search.best_params_}")
print(f"Best CV accuracy: {grid_search.best_score_:.3f}")

# 在测试集上评估最优模型
best_pipe = grid_search.best_estimator_
test_accuracy = best_pipe.score(X_test, y_test)
print(f"Test accuracy: {test_accuracy:.3f}")
```

---

## Common Pitfalls

1. **数据泄露（CRITICAL）** — 在 train/test split 之前进行标准化、PCA 或特征选择
   会导致模型在测试集上虚高。始终先 split，再通过 Pipeline 处理。

2. **类别不平衡** — 水生生物数据中不同种群样本量往往不均。务必设置
   `class_weight="balanced"` 或使用 SMOTE 过采样。

3. **基因数 >> 样本数** — 基因组数据通常是高维小样本（p >> n 问题）。
   必须先做特征筛选或降维（PCA），否则随机森林等模型容易过拟合。

4. **随机种子** — 所有涉及随机性的步骤（train_test_split、RandomForest、PCA）
   必须设置 `random_state` 以确保可重复性。

5. **RFECV 计算开销** — 当特征数超过 20000 时，RFECV 可能非常慢。
   建议先用方差过滤筛选 top 2000-5000 基因，再进行 RFECV。

6. **聚类数选择** — AgglomerativeClustering 需要预设 n_clusters。
   使用轮廓系数（silhouette_score）或 gap statistic 辅助选择，
   不要凭直觉设定。

7. **PCA 输入数据** — PCA 对量纲敏感，必须先 StandardScaler 标准化。
   否则高表达基因会主导主成分。

---

## Verification Checklist

- [ ] train/test split 在所有预处理步骤之前执行
- [ ] Pipeline 封装了 scaler + 模型（StandardScaler 在训练集 fit，测试集 transform）
- [ ] `random_state` 已设置以保证可重复性
- [ ] `class_weight="balanced"` 用于处理类别不平衡
- [ ] 交叉验证使用 StratifiedKFold（保持类别比例）
- [ ] 高维数据（p >> n）已做特征筛选或 PCA 降维
- [ ] 测试集仅在最终评估时使用一次（不参与超参数调优）
- [ ] RFECV 在训练集上运行（非全量数据）
- [ ] 聚类结果使用轮廓系数验证
- [ ] PCA 碎石图显示前 2-3 个主成分累计方差解释率 > 50%
