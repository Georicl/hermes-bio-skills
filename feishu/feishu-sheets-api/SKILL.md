---
name: feishu-sheets-api
description: >
  Use when creating and managing Feishu spreadsheets (electronic tables) via OpenAPI — covers
  spreadsheet CRUD, sheet management, data read/write, cell styles, merge/split, rows/columns,
  filter, conditional formatting, float images, and data validation with verified parameter corrections.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [feishu, sheets, spreadsheet, excel, data, openapi]
    related_skills: [feishu-docx-api, feishu-bitable-api]
---

# Feishu Sheets API — Complete Guide to Spreadsheets

## Overview

Complete API operations for Feishu spreadsheets (Excel-like). Covers
spreadsheet create/get/update, sheet management, data read/write (single
range/multi-range/append/prepend/batch write), cell styles, merge/split,
row/column operations, filters, conditional formatting, and floating images.
Includes 18/28 verified APIs and annotations for 8 known parameter issues.

Core value: the Agent can complete the full workflow from spreadsheet creation
to data population and styling, avoiding known API parameter traps.

## When to Use

- User needs to create a Feishu spreadsheet (Excel-like table)
- Writing/reading data in spreadsheets
- Setting cell styles and merging cells
- Managing sheets (add/remove/rename) and rows/columns (add/remove/hide)
- Setting conditional formatting or floating images

**Not suitable for:**
- Creating cloud documents (docx) → use `feishu-docx-api`
- Operating multi-dimensional tables (Bitable) → use `feishu-bitable-api`
- Sending Feishu messages → out of scope

**Security constraints:**
- Never hard-code `{app_id}` and `{app_secret}`; always request them from the user
- Data writes are overwrite operations (PUT); confirm the range before writing to avoid overwriting existing data
- Data operations on a single document are serial only; concurrent writes to one spreadsheet are not allowed

## Input

| Parameter | Description | Required |
|-----------|-------------|----------|
| `{app_id}` | Feishu app App ID | yes |
| `{app_secret}` | Feishu app App Secret | yes |
| `{spreadsheet_token}` | Spreadsheet token (from the URL for existing sheets) | for operating existing sheets |
| `{sheet_id}` | Sheet ID (obtained via query API) | for data operations |
| `{range}` | Data range, format `{sheet_id}!A1:D10` | for reading/writing data |
| `{values}` | Two-dimensional data array | for writing |

## Output

| Artifact | Description |
|----------|-------------|
| `spreadsheet_token` | Unique spreadsheet identifier |
| `sheet_id` | Sheet ID |
| Spreadsheet URL | Access link |
| Read `values` | Two-dimensional array data |

## One-Shot Recipe

### Token initialization and generic API function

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

### Basic concepts

- **spreadsheetToken (`st`)**: unique spreadsheet identifier from the URL `https://xxx.feishu.cn/sheets/{token}`
- **sheetId (`sid`)**: unique sheet identifier obtained via query API
- **range**: data range, format `{sheetId}!{start}:{end}`, e.g. `0bdf12!A1:D10`

### Decision routing

| User need | Handling path | API version |
|-----------|---------------|-------------|
| Create/get/modify spreadsheets | → Spreadsheet management | v3 |
| Manage sheets (add/remove/rename) | → Sheet management | v2 |
| Write/read data | → Data read/write | v2 |
| Set cell styles | → Styling | v2 |
| Merge/split cells | → Merge/split | v2 |
| Add/remove rows/columns, hide/show | → Row/column operations | v2 |
| Set conditional formatting | → Conditional formatting | v2 |
| Add floating images | → Floating images | v3 |
| Find/replace | → ⚠️ known issue | v3 (may fail) |
| Filter | → ⚠️ filter_type values unknown | v3 (may fail) |
| Data validation | → ⚠️ type values unknown | v2 (may fail) |
| Protected ranges | → ⚠️ possibly unavailable | v2 (may fail) |

### Spreadsheet management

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

### Sheet management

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

### Data read/write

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

### Cell styles

**Both `range` and `style` must be nested inside `appendStyle`**, not top-level
sibling fields.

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

### Merge/split cells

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

### Row/column operations

**Adding rows/columns uses `length` instead of `endIndex`** — passing `endIndex`
returns a "dimension length is nil" error.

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

### Conditional formatting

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

### Floating images (v3)

**Recommended sizes**:

| Use case | width (px) | height (px) | Notes |
|----------|-----------|-------------|-------|
| Small icons/markers | 100-150 | 100-150 | Cover a single cell |
| Data illustrations | 200-300 | 150-200 | Cover a 2-3 column area |
| Charts/large images | 400-600 | 300-400 | Cover multi-row multi-column areas |

Default recommendation: `width: 200, height: 150`. `offset_x` and `offset_y`
default to 0.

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

### ⚠️ APIs with known issues

The following API parameter formats differ from the documentation and may fail
in practice:

**Find/replace** — the `find` field name is correct but value validation fails
(reports `"find is required"`):

```python
# 实测失败 — 字段校验不过
r = api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/find', {
    'find_condition': {'find': '张三', 'range': f'{sid}!A1:D10', 'revision': -1}
})
# code=99992402 "find is required"
```

**Filter** — valid `filter_type` values unknown (all tested values return `Wrong Filter Value`):

```python
api('POST', f'/open-apis/sheets/v3/spreadsheets/{st}/sheets/{sid}/filter', {
    'range': f'{sid}!A1:D10', 'col': 'A',
    'condition': {'range': f'{sid}!A1:A1', 'filter_type': 'is_not_empty'}
})
# code=1310236 "Wrong Filter Value"
# 获取筛选和删除筛选可用
```

**Data validation** — `dataValidationType` enum values unknown:

```python
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/dataValidation', {
    'range': f'{sid}!A2:A10',
    'dataValidation': {'condition': {'type': 'numberBetween', 'values': ['0', '100']}, 'strict': 'false'}
})
# code=90204 "invalid dataValidationType"
# GET 查询可用
```

**Protected ranges** — returns `"invalid operation"` in practice:

```python
api('POST', f'/open-apis/sheets/v2/spreadsheets/{st}/protected_dimension', {
    'addProtectedDimension': [{
        'dimension': {'sheetId': sid, 'majorDimension': 'ROWS', 'startIndex': 0, 'endIndex': 1},
        'description': '标题行保护'
    }]
})
# code=90204 "invalid operation"
```

**Filter views** — some tenants return 404 Not Found.

## Common Pitfalls

1. **Style-setting nested structure** → `range` and `style` must be nested inside
   `appendStyle`, not top-level sibling fields. Passing `{'range': ...,
   'style': ...}` directly fails.

2. **Adding rows/columns uses `length`, not `endIndex`** → passing `endIndex`
   returns a `"dimension length is nil"` (code=90204) error. Correct usage:
   `{'startIndex': 20, 'length': 5}`.

3. **Hiding rows/columns uses `visible`, not `hidden`** → the `hidden` field does
   not exist and reports `"Missing required parameter: DimensionProperties"`.
   Correct usage: `dimensionProperties: {visible: False}`.

4. **Inconsistent color value formats** → style `backgroundColor` accepts hex
   strings like `"#4472C4"` or RGB floats like `{red: 0.27, green: 0.45, blue:
   0.77}`. Both are verified working.

5. **Mixing v2/v3 API paths** → spreadsheet creation and sheet queries use v3;
   data read/write, rows/columns, and styles use v2. Mixing versions causes 404.

6. **A single document only allows serial writes** → concurrent writes to one
   document fail. Use `values_batch_update` to submit multi-range writes in one
   call.

7. **Data writes are overwrite operations** → PUT `/values` overwrites existing
   data in the range. Use `values_append` to append and `values_prepend` to
   prepend.

8. **Floating images need explicit sizes** → `width` and `height` are required
   parameters. Images may be too large or too small without reasonable sizes.
   Default recommendation: `width: 200, height: 150`.

## Usage limits

| Limit item | Value |
|------------|-------|
| Sheet count | ≤300 |
| Column count | ≤13,000 columns (including empty) |
| Cell count | ≤5,000,000 |
| Characters per cell | ≤40,000 |
| Spreadsheet creation | 20 req/min |
| Data read/write | 100 req/s, serial |
| Sheet operations | 100 req/s |
| Find | 100 req/min |
| Replace | 20 req/min |
| Filter create/update | 20 req/min |

## API path quick reference

| Operation | Method | Path |
|-----------|--------|------|
| Create spreadsheet | POST | /sheets/v3/spreadsheets |
| Get info | GET | /sheets/v3/spreadsheets/:st |
| Update properties | PUT | /sheets/v3/spreadsheets/:st |
| Query sheets | GET | /sheets/v3/spreadsheets/:st/sheets/query |
| Operate sheets | POST | /sheets/v2/spreadsheets/:st/sheets_batch_update |
| Write data | PUT | /sheets/v2/spreadsheets/:st/values |
| Read range | GET | /sheets/v2/spreadsheets/:st/values/:range |
| Batch read | GET | /sheets/v2/spreadsheets/:st/values_batch_get |
| Append data | POST | /sheets/v2/spreadsheets/:st/values_append |
| Prepend data | POST | /sheets/v2/spreadsheets/:st/values_prepend |
| Batch write | POST | /sheets/v2/spreadsheets/:st/values_batch_update |
| Set style | PUT | /sheets/v2/spreadsheets/:st/style |
| Batch style | PUT | /sheets/v2/spreadsheets/:st/styles_batch_update |
| Merge cells | POST | /sheets/v2/spreadsheets/:st/merge_cells |
| Split cells | POST | /sheets/v2/spreadsheets/:st/unmerge_cells |
| Add rows/columns | POST | /sheets/v2/spreadsheets/:st/dimension_range |
| Insert rows/columns | POST | /sheets/v2/spreadsheets/:st/insert_dimension_range |
| Update rows/columns | PUT | /sheets/v2/spreadsheets/:st/dimension_range |
| Delete rows/columns | DELETE | /sheets/v2/spreadsheets/:st/dimension_range |
| Move rows/columns | POST | /sheets/v3/spreadsheets/:st/sheets/:sid/move_dimension |
| Conditional formats | POST/GET/DELETE | /sheets/v2/.../condition_formats |
| Floating image CRUD | POST/GET/PATCH/DELETE | /sheets/v3/.../float_images |

## Verification Checklist

- [ ] Frontmatter `name` lowercase+hyphens, ≤64 chars
- [ ] `description` starts with "Use when", ≤1024 chars
- [ ] File path matches `feishu/feishu-sheets-api/SKILL.md`
- [ ] Token retrieval + api() function runnable (after substituting {app_id}/{app_secret})
- [ ] Style setting uses the `appendStyle: {range, style}` nested structure
- [ ] Adding rows/columns uses `length` instead of `endIndex`
- [ ] Hiding rows/columns uses `dimensionProperties: {visible: False}` instead of `hidden`
- [ ] v2/v3 API paths correct (v3 for spreadsheet+sheet queries, v2 for data+rows/columns+styles)
- [ ] Known-issue APIs (find/replace/filter/data validation/protected ranges) annotated with ⚠️
- [ ] Floating images have reasonable width/height (default 200×150 recommended)
- [ ] Overwrite-operation warning for data writes stated in Common Pitfalls
- [ ] No hard-coded credentials
- [ ] `related_skills` bidirectionally consistent (feishu-docx-api and feishu-bitable-api also reference this skill)
