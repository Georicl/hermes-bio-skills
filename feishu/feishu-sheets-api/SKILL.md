---
name: feishu-sheets-api
description: >
  Use when creating and managing Feishu spreadsheets (electronic tables) via OpenAPI — covers
  spreadsheet CRUD, sheet management, data read/write, cell styles, merge/split, rows/columns,
  filter, conditional formatting, float images, and data validation with verified parameter corrections.
version: 1.0.0
author: Hermes Agent
license: MIT
metadata:
  hermes:
    tags: [feishu, sheets, spreadsheet, excel, data, openapi]
    related_skills: [feishu-docx-api, feishu-bitable-api]
---

# Feishu Sheets API — 电子表格完整操作指南

## Overview

飞书电子表格（类 Excel）的完整 API 操作技能。覆盖表格创建/获取/更新、工作表管理、数据读写（单范围/多范围/追加/前插/批量写入）、单元格样式、合并拆分、行列操作、筛选、条件格式、浮动图片。包含 18/28 已验证通过的 API 及 8 个已知参数问题的标注。

核心价值：Agent 可据此技能完成电子表格从创建到数据填充、样式设置的全流程，并避开已知的 API 参数陷阱。

## When to Use

- 用户要求创建飞书电子表格（类 Excel 表格）
- 需要向电子表格写入/读取数据
- 需要设置单元格样式、合并单元格
- 需要管理工作表（增删改名）、行列（增删隐藏）
- 需要设置条件格式或浮动图片

**不适用于：**
- 创建云文档（docx） → 使用 `feishu-docx-api`
- 操作多维表格（Bitable） → 使用 `feishu-bitable-api`
- 发送飞书消息 → 不在本技能范围

**安全约束：**
- 不在代码中硬编码 `{app_id}` 和 `{app_secret}`，必须向用户索取
- 数据写入为覆盖操作（PUT），操作前确认范围正确，避免覆盖已有数据
- 单个文档数据操作只能串行，不可并发写入同一表格

## Input

| 参数 | 说明 | 必填 |
|------|------|------|
| `{app_id}` | 飞书应用 App ID | 是 |
| `{app_secret}` | 飞书应用 App Secret | 是 |
| `{spreadsheet_token}` | 电子表格 token（已有表格时，从 URL 获取） | 操作已有表格时需要 |
| `{sheet_id}` | 工作表 ID（通过查询接口获取） | 数据操作时需要 |
| `{range}` | 数据范围，格式 `{sheet_id}!A1:D10` | 读写数据时需要 |
| `{values}` | 二维数组数据 | 写入时需要 |

## Output

| 产出 | 说明 |
|------|------|
| `spreadsheet_token` | 电子表格唯一标识 |
| `sheet_id` | 工作表 ID |
| 电子表格 URL | 访问链接 |
| 读取的 `values` | 二维数组格式的数据 |

## One-Shot Recipe

### Token 初始化与通用 API 函数

```python
import json, urllib.request, io

AID = '{app_id}'
ASEC = '{app_secret}'

def get_token():
    r = json.loads(urllib.request.urlopen(urllib.request.Request(
        'https://open.feishu.cn/open-apis/auth/v3/tenant_access_token/internal',
        data=json.dumps({'app_id': AID, 'app_secret': ASEC}).encode(),
        headers={'Content-Type': 'application/json'})).read())
    return r['tenant_access_token']

TOKEN = get_token()
H = {'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {TOKEN}'}

def api(method, path, body=None):
    d = json.dumps(body).encode() if body else None
    req = urllib.request.Request(f'https://open.feishu.cn{path}', data=d, method=method, headers=H)
    try:
        return json.loads(urllib.request.urlopen(req).read())
    except urllib.error.HTTPError as e:
        return {'code': e.code, 'msg': json.loads(e.read()).get('msg', '')}
```

### 基础概念

- **spreadsheetToken (`st`)**：电子表格唯一标识，从 URL `https://xxx.feishu.cn/sheets/{token}` 获取
- **sheetId (`sid`)**：工作表唯一标识，通过查询接口获取
- **range**：数据范围，格式 `{sheetId}!{开始}:{结束}`，如 `0bdf12!A1:D10`

### 决策路由

| 用户需求 | 处理路径 | API 版本 |
|---------|---------|---------|
| 创建/获取/修改表格 | → Spreadsheet 管理 | v3 |
| 管理工作表（增删改名） | → Sheet 管理 | v2 |
| 写入/读取数据 | → 数据读写 | v2 |
| 设置单元格样式 | → 样式设置 | v2 |
| 合并/拆分单元格 | → 合并拆分 | v2 |
| 增删行列、隐藏/显示 | → 行列操作 | v2 |
| 设置条件格式 | → 条件格式 | v2 |
| 添加浮动图片 | → 浮动图片 | v3 |
| 查找/替换 | → ⚠️ 已知问题 | v3（可能失败） |
| 筛选 | → ⚠️ filter_type 值未查明 | v3（可能失败） |
| 数据校验 | → ⚠️ type 值未查明 | v2（可能失败） |
| 保护范围 | → ⚠️ 可能不可用 | v2（可能失败） |

### Spreadsheet 管理

```python
# 创建
r = api('POST', '/open-apis/sheets/v3/spreadsheets', {'title': '表格名称'})
st = r['data']['spreadsheet']['spreadsheet_token']
url = r['data']['spreadsheet']['url']

# 获取信息
r = api('GET', f'/open-apis/sheets/v3/spreadsheets/{st}')

# 修改属性
api('PUT', f'/open-apis/sheets/v3/spreadsheets/{st}', {'title': '新标题'})
```

### Sheet 管理

```python
# 查询工作表
r = api('GET', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/query')
sid = r['data']['items'][0]['sheet_id']

# 新增工作表
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/sheets_batch_update', {
    'requests': [{'addSheet': {'properties': {'title': '新工作表'}}}]})

# 删除工作表
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/sheets_batch_update', {
    'requests': [{'deleteSheet': {'sheetId': sid}}]})

# 改名
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/sheets_batch_update', {
    'requests': [{'updateSheet': {'sheetId': sid, 'title': '新名字'}}]})
```

### 数据读写

```python
# 写入数据（PUT 覆盖）
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/values', {
    'valueRange': {
        'range': f'{sid}!A1:D4',
        'values': [
            ['姓名', '年龄', '城市', '分数'],
            ['张三', 25, '北京', 92],
            ['李四', 30, '上海', 88],
        ]
    }
})

# 读取单个范围
r = api('GET', f'/open-apis/sheets/v2/spreadsheets/{st}/values/{sid}!A1:D4')
values = r['data']['valueRange']['values']  # 二维数组

# 读取多个范围
r = api('GET', f'/open-apis/sheets/v2/spreadsheets/{st}/values_batch_get?ranges={sid}!A1:A2&ranges={sid}!C1:C2')

# 追加数据（自动找空行）
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/values_append', {
    'valueRange': {'range': sid, 'values': [['新数据', 10, '新城市', 95]]}})

# 前插数据（在指定行前插入）
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/values_prepend', {
    'valueRange': {'range': sid, 'values': [['前插行', '...']]}})

# 批量写入（同时写入多个范围）
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/values_batch_update', {
    'data': [
        {'range': f'{sid}!A5:C5', 'values': [['批量', '写入', '测试']]},
        {'range': f'{sid}!E1', 'values': [['备注']]},
    ]
})
```

### 单元格样式

**`range` 和 `style` 都必须嵌套在 `appendStyle` 内部**，不是平级字段。

```python
# 设置单个范围样式
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/style', {
    'appendStyle': {
        'range': f'{sid}!A1:D1',
        'style': {
            'bold': True,
            'fontSize': 12,
            'font': "Microsoft YaHei",
            'backgroundColor': {'red': 0.27, 'green': 0.45, 'blue': 0.77},  # 0~1 float
            'foregroundColor': {'red': 1.0, 'green': 1.0, 'blue': 1.0},
            'horizontalAlignment': 1,  # 1=居中, 2=左, 3=右
            'verticalAlignment': 1,    # 1=居中, 2=上, 3=下
            'italic': False,
        }
    }
})

# 批量设置样式
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/styles_batch_update', {
    'data': [
        {'range': f'{sid}!A1:D1', 'style': {'bold': True, 'fontSize': 12}},
        {'range': f'{sid}!A2:D10', 'style': {'fontSize': 10}},
    ]
})
```

### 合并/拆分单元格

```python
# 合并
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/merge_cells', {
    'range': f'{sid}!E1:E3', 'mergeType': 'MERGE_ALL'  # MERGE_ALL/MERGE_ROWS/MERGE_COLUMNS
})

# 拆分
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/unmerge_cells', {
    'range': f'{sid}!E1:E3'
})
```

### 行列操作

**增加行列使用 `length` 而非 `endIndex`** — 传 `endIndex` 会得到 "dimension length is nil" 错误。

```python
# 增加行（用 length）
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 20, 'length': 5}
})

# 插入行列
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/insert_dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 1, 'endIndex': 2}
})

# 隐藏行（用 visible，不是 hidden）
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 5, 'endIndex': 6},
    'dimensionProperties': {'visible': False}
})

# 显示行
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 5, 'endIndex': 6},
    'dimensionProperties': {'visible': True}
})

# 设置行高
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 0, 'endIndex': 1},
    'updateDimensionRange': {'pixelSize': 50}
})

# 设置列宽
api('PUT', f'/open-apis/sheets/v2/spreadsheets/{st}/dimension_range', {
    'dimension': {'sheetId': sid, 'majorDimension': 'COLUMNS', 'startIndex': 0, 'endIndex': 3},
    'updateDimensionRange': {'pixelSize': 120}
})

# 移动行列
api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/move_dimension', {
    'source': {'majorDimension': 'ROWS', 'startIndex': 2, 'endIndex': 3},
    'destinationIndex': 0
})
```

### 条件格式

```python
# 创建
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/condition_formats/batch_create', {
    'condition_formats': [{
        'sheet_id': sid,
        'ranges': [f'{sid}!A1:D10'],
        'rule_type': 'cellIs',   # cellIs/containsText/timePeriod/aboveBelow
        'rule': {
            'type': 'greaterOrEqual', 'value': ['90'],
            'format': {'backgroundColor': '#C6EFCE', 'foregroundColor': '#006100'}
        }
    }]
})

# 获取
r = api('GET', f'/open-apis/sheets/v2/spreadsheets/{st}/condition_formats?sheet_id={sid}')

# 删除
api('DELETE', f'/open-apis/sheets/v2/spreadsheets/{st}/condition_formats/batch_delete', {
    'condition_ids': [id1, id2]
})
```

### 浮动图片 (v3)

**推荐尺寸**：

| 用途 | width (px) | height (px) | 说明 |
|------|-----------|------------|------|
| 小图标/标记 | 100-150 | 100-150 | 覆盖单个单元格 |
| 数据配图 | 200-300 | 150-200 | 覆盖 2-3 列区域 |
| 图表/大图 | 400-600 | 300-400 | 覆盖多行多列区域 |

默认推荐 `width: 200, height: 150`。`offset_x` 和 `offset_y` 默认为 0。

```python
# 先上传图片获取 file_token
img = urllib.request.urlopen('{image_url}').read()
b = '----Boundary7MA4YWxkTrZu0gW'
body = io.BytesIO()
body.write(f'--{b}\r\n'.encode())
body.write(b'Content-Disposition: form-data; name="file"; filename="logo.png"\r\n')
body.write(b'Content-Type: image/png\r\n\r\n')
body.write(img); body.write(b'\r\n')
for n, v in [('file_name', 'logo.png'), ('parent_type', 'sheet_image'),
             ('parent_node', st), ('size', str(len(img)))]:
    body.write(f'--{b}\r\nContent-Disposition: form-data; name="{n}"\r\n\r\n{v}\r\n'.encode())
body.write(f'--{b}--\r\n'.encode())
req = urllib.request.Request('https://open.feishu.cn/open-apis/drive/v1/medias/upload_all',
    data=body.getvalue(), method='POST',
    headers={'Authorization': f'Bearer {TOKEN}', 'Content-Type': f'multipart/form-data; boundary={b}'})
ft = json.loads(urllib.request.urlopen(req).read())['data']['file_token']

# 创建浮动图片
api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/float_images', {
    'float_image': {
        'float_image_id': 'img001', 'file_token': ft,
        'range': f'{sid}!A1', 'width': 200, 'height': 200, 'offset_x': 0, 'offset_y': 0
    }
})

# 查询/获取/更新/删除
api('GET', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/float_images/query')
api('GET', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/float_images/img001')
api('PATCH', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/float_images/img001',
    {'width': 300, 'height': 300})
api('DELETE', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/float_images/img001')
```

### ⚠️ 已知问题的 API

以下 API 参数格式与文档有差异，实测可能失败：

**查找/替换** — `find` 字段名正确但值校验失败（报 `"find is required"`）：

```python
# 实测失败 — 字段校验不过
r = api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/find', {
    'find_condition': {'find': '张三', 'range': f'{sid}!A1:D10', 'revision': -1}
})
# code=99992402 "find is required"
```

**筛选** — `filter_type` 有效值未查明（所有测试值返回 `Wrong Filter Value`）：

```python
api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/filter', {
    'range': f'{sid}!A1:D10', 'col': 'A',
    'condition': {'range': f'{sid}!A1:A1', 'filter_type': 'is_not_empty'}
})
# code=1310236 "Wrong Filter Value"
# 获取筛选和删除筛选可用
```

**数据校验** — `dataValidationType` 枚举值未查明：

```python
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/dataValidation', {
    'range': f'{sid}!A2:A10',
    'dataValidation': {'condition': {'type': 'numberBetween', 'values': ['0', '100']}, 'strict': 'false'}
})
# code=90204 "invalid dataValidationType"
# GET 查询可用
```

**保护范围** — 实测返回 `"invalid operation"`：

```python
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/protected_dimension', {
    'addProtectedDimension': [{
        'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 0, 'endIndex': 1},
        'description': '标题行保护'
    }]
})
# code=90204 "invalid operation"
```

**筛选视图** — 部分租户返回 404 Not Found。

## Common Pitfalls

1. **样式设置嵌套结构** → `range` 和 `style` 必须嵌套在 `appendStyle` 内部，不是顶层平级字段。直接传 `{'range': ..., 'style': ...}` 会失败。

2. **增加行列用 `length` 不是 `endIndex`** → 传 `endIndex` 会得到 `"dimension length is nil"` (code=90204) 错误。正确做法：`{'startIndex': 20, 'length': 5}`。

3. **隐藏行列用 `visible` 不是 `hidden`** → `hidden` 字段不存在，会报 `"Missing required parameter: DimensionProperties"`。正确做法：`dimensionProperties: {visible: False}`。

4. **颜色值格式不一致** → 样式中 `backgroundColor` 可用 hex 字符串 `"#4472C4"` 或 RGB float `{red: 0.27, green: 0.45, blue: 0.77}`。两种方式都已验证可用。

5. **v2/v3 API 路径混用** → 表格创建和工作表查询用 v3，数据读写/行列/样式用 v2。混用版本会导致 404。

6. **单个文档只能串行写入** → 并发写入同一文档会失败。多范围写入用 `values_batch_update` 一次提交。

7. **写入数据是覆盖操作** → PUT `/values` 会覆盖指定范围内的已有数据。追加数据用 `values_append`，前插用 `values_prepend`。

8. **浮动图片需指定尺寸** → `width` 和 `height` 为必填参数。未指定合理尺寸时图片可能过大或过小。默认推荐 `width: 200, height: 150`。

## 使用限制

| 限制项 | 值 |
|--------|-----|
| 工作表数量 | ≤300 个 |
| 列数量 | ≤13,000 列（含空列） |
| 单元格数量 | ≤5,000,000 个 |
| 单格字符 | ≤40,000 字符 |
| 创建表格 | 20 次/分钟 |
| 数据读写 | 100 次/秒，串行 |
| 工作表操作 | 100 次/秒 |
| 查找 | 100 次/分钟 |
| 替换 | 20 次/分钟 |
| 筛选创建/更新 | 20 次/分钟 |

## API 路径速查

| 操作 | 方法 | 路径 |
|------|------|------|
| 创建表格 | POST | /sheets/v3/spreadsheets |
| 获取信息 | GET | /sheets/v3/spreadsheets/:st |
| 修改属性 | PUT | /sheets/v3/spreadsheets/:st |
| 查询工作表 | GET | /sheets/v3/spreadsheets/:st/sheets/query |
| 操作工作表 | POST | /sheets/v2/spreadsheets/:st/sheets_batch_update |
| 写入数据 | PUT | /sheets/v2/spreadsheets/:st/values |
| 读取范围 | GET | /sheets/v2/spreadsheets/:st/values/:range |
| 批量读取 | GET | /sheets/v2/spreadsheets/:st/values_batch_get |
| 追加数据 | POST | /sheets/v2/spreadsheets/:st/values_append |
| 前插数据 | POST | /sheets/v2/spreadsheets/:st/values_prepend |
| 批量写入 | POST | /sheets/v2/spreadsheets/:st/values_batch_update |
| 设置样式 | PUT | /sheets/v2/spreadsheets/:st/style |
| 批量样式 | PUT | /sheets/v2/spreadsheets/:st/styles_batch_update |
| 合并单元格 | POST | /sheets/v2/spreadsheets/:st/merge_cells |
| 拆分单元格 | POST | /sheets/v2/spreadsheets/:st/unmerge_cells |
| 增加行列 | POST | /sheets/v2/spreadsheets/:st/dimension_range |
| 插入行列 | POST | /sheets/v2/spreadsheets/:st/insert_dimension_range |
| 更新行列 | PUT | /sheets/v2/spreadsheets/:st/dimension_range |
| 删除行列 | DELETE | /sheets/v2/spreadsheets/:st/dimension_range |
| 移动行列 | POST | /sheets/v3/spreadsheets/:st/sheets/:sid/move_dimension |
| 条件格式 | POST/GET/DELETE | /sheets/v2/.../condition_formats |
| 浮动图片 CRUD | POST/GET/PATCH/DELETE | /sheets/v3/.../float_images |

## Verification Checklist

- [ ] Frontmatter `name` 为小写+连字符，≤64 字符
- [ ] `description` 以 "Use when" 开头，≤1024 字符
- [ ] 文件路径匹配 `feishu/feishu-sheets-api/SKILL.md`
- [ ] Token 获取 + api() 函数可运行（替换 {app_id}/{app_secret} 后）
- [ ] 样式设置使用 `appendStyle: {range, style}` 嵌套结构
- [ ] 增加行列使用 `length` 而非 `endIndex`
- [ ] 隐藏行列使用 `dimensionProperties: {visible: False}` 而非 `hidden`
- [ ] v2/v3 API 路径使用正确（v3 用于表格+工作表查询，v2 用于数据+行列+样式）
- [ ] 已知问题 API（查找/替换/筛选/数据校验/保护范围）已标注 ⚠️
- [ ] 浮动图片设置了合理的 width/height（默认推荐 200×150）
- [ ] 写入数据为覆盖操作的警告已在 Common Pitfalls 中说明
- [ ] 无硬编码凭据
- [ ] `related_skills` 双向一致（feishu-docx-api 和 feishu-bitable-api 也引用了本技能）
