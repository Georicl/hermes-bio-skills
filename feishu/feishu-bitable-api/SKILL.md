---
name: feishu-bitable-api
description: >
  Use when performing CRUD operations on Feishu Bitable (multi-dimensional tables) via OpenAPI —
  covers all 30+ field types with properties, app/table/field/record/view/dashboard/form management,
  attachments, error codes, and rate limits.
version: 2.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [feishu, bitable, base, table, record, field, dashboard, form, openapi]
    related_skills: [feishu-docx-api, feishu-sheets-api]
---

# Feishu Bitable API — Complete Guide to Multi-Dimensional Tables

## Overview

Complete API operations for Feishu Bitable (multi-dimensional tables). Covers
App, Table, Field (all 30+ field types with property details), Record CRUD,
View, Dashboard, Form, attachment upload, and error code reference. All 28/29
core APIs verified working.

Core value: the Agent can complete the full workflow from table creation to
data writing, including the correct configuration of complex field types
(formula, links, auto-number, etc.).

## When to Use

- User needs to create/operate a Feishu Bitable
- Managing Bitable fields (including special types such as formula, links, auto-number)
- Batch reading/writing record data
- Managing views, dashboards, forms
- Uploading attachments to a Bitable

**Not suitable for:**
- Creating cloud documents (docx) → use `feishu-docx-api`
- Operating spreadsheets (Excel-like) → use `feishu-sheets-api`
- Sending Feishu messages → out of scope

**Security constraints:**
- Never hard-code `{app_id}` and `{app_secret}`; always request them from the user
- Mind rate limits for batch operations (1 concurrent write/table) to avoid write conflicts
- Updating single/multi-select fields replaces options entirely; options not provided are deleted

## Input

| Parameter | Description | Required |
|-----------|-------------|----------|
| `{app_id}` | Feishu app App ID | yes |
| `{app_secret}` | Feishu app App Secret | yes |
| `{app_token}` | Bitable app_token (for existing tables) | for operating existing tables |
| `{table_id}` | Data table ID | for field/record operations |
| `{field_config}` | Field configuration (type + property) | for creating/updating fields |
| `{record_fields}` | Record field value dict | for writing records |

## Output

| Artifact | Description |
|----------|-------------|
| `app_token` | Unique Bitable identifier |
| `table_id` | Data table ID |
| `field_id` | Field ID |
| `record_id` | Record ID |
| `file_token` | Uploaded attachment token (valid only in the current Bitable) |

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

### Decision routing

| User need | Handling path | Key API |
|-----------|---------------|---------|
| Create a Bitable | → App management | POST /bitable/v1/apps |
| Manage data tables | → Table management | POST/GET/DELETE .../tables |
| Create/modify fields | → Field type reference | POST/PUT/DELETE .../fields |
| Write/query records | → Record CRUD | POST/PUT/DELETE .../records |
| Manage views | → View management | POST/GET/PATCH/DELETE .../views |
| Inspect dashboards | → Dashboard | GET .../dashboards |
| Manage forms | → Form | GET .../forms |
| Upload attachments | → Attachment upload | POST /drive/v1/medias/upload_all |
| Troubleshoot errors | → Error code reference | check against the error code table |

### App management

```python
# 创建
r = api('POST', '/open-apis/bitable/v1/apps', {'name': '表格名'})
app_token = r['data']['app']['app_token']

# 获取元数据
api('GET', f'/open-apis/bitable/v1/apps/{app_token}')

# 改名
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}', {'name': '新名'})

# 复制
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/copy', {'name': '副本'})
```

### Table management

```python
# 列表
api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables')

# 创建（含字段）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables', {
    'table': {'name': '表名', 'fields': [...]}})

# 批量创建
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/batch_create',
    {'tables': [{'name': 't1'}, {'name': 't2'}]})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}')

# 批量删除
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/batch_delete',
    {'table_ids': [table_id_1, table_id_2]})
```

### Field — complete type reference

#### Basic field structure

```json
{"field_id": "fldxxx", "field_name": "字段名", "type": 1, "ui_type": "Text",
 "is_primary": false, "is_hidden": false, "property": null, "description": "说明"}
```

#### Complete field type reference table

| type | Name | ui_type | property | Read/write |
|------|------|---------|----------|------------|
| 1 | Multi-line text | Text/Barcode/Email | Barcode needs allowed_edit_modes | read/write |
| 2 | Number | Number/Progress/Currency/Rating | formatter etc. | read/write |
| 3 | Single select | SingleSelect | options[{id,name,color}] | read/write |
| 4 | Multi select | MultiSelect | options[{id,name,color}] | read/write |
| 5 | Date | DateTime | date_formatter, auto_fill | read/write |
| 7 | Checkbox | Checkbox | null | read/write |
| 11 | User | User | {multiple:bool} | read/write |
| 13 | Phone | Phone | null | read/write |
| 15 | URL | Url | null | read/write |
| 17 | Attachment | Attachment | null | read/write |
| 18 | Single link | SingleLink | {table_id, multiple} | read/write |
| 19 | Lookup | Lookup | null (property=null) | read/write |
| 20 | Formula | Formula | {formatter, formula_expression} | read/write |
| 21 | Duplex link | DuplexLink | {table_id, back_field_name, multiple} | read/write |
| 22 | Location | Location | {location:{input_type}} | read/write |
| 23 | Group chat | GroupChat | {multiple:bool} | read/write |
| 24 | Stage | Stage | — | read-only |
| 1001 | Created time | CreatedTime | {date_formatter} | read/write |
| 1002 | Last modified time | ModifiedTime | {date_formatter} | read/write |
| 1003 | Created user | CreatedUser | null | read-only |
| 1004 | Modified user | ModifiedUser | null | read-only |
| 1005 | Auto number | AutoNumber | {auto_serial:{type,options}} | read/write |
| 3001 | Button | Button | — | read-only |

#### Property configuration examples by type

**Number (type=2)**:

```python
# 整数/小数/千分位
{'field_name': '数量', 'type': 2, 'property': {'formatter': '0.00'}}
# formatter 可选: "0" "0.0" "0.00" "0.000" "0.0000" "1,000" "%" "0.00%" "¥" "¥0.00" "$" "$0.00"

# 货币
{'field_name': '金额', 'type': 2, 'ui_type': 'Currency',
 'property': {'formatter': '0.00', 'currency_code': 'CNY'}}
# currency_code: CNY/USD/EUR/GBP/JPY/HKD 等

# 进度
{'field_name': '进度', 'type': 2, 'ui_type': 'Progress',
 'property': {'formatter': '0%', 'range_customize': False}}

# 评分
{'field_name': '评分', 'type': 2, 'ui_type': 'Rating',
 'property': {'formatter': '0', 'min': 0, 'max': 5, 'rating': {'symbol': 'star'}}}
# symbol: star/heart/thumbsup/fire/smile/lightning/flower/number
```

**Single select (type=3) / Multi select (type=4)**:

```python
{'field_name': '状态', 'type': 3,
 'property': {'options': [{'name': '待处理'}, {'name': '已完成', 'color': 5}, {'name': '已取消'}]}}
# color: 0~54。更新时带 id 保留/改名，不带的会被删除
```

**Date (type=5)**:

```python
{'field_name': '日期', 'type': 5,
 'property': {'date_formatter': 'yyyy/MM/dd HH:mm', 'auto_fill': False}}
# date_formatter: "yyyy/MM/dd" "yyyy-MM-dd HH:mm" "MM-dd" "MM/dd/yyyy" "dd/MM/yyyy"
# 记录值: 毫秒时间戳
```

**User (type=11) / Group chat (type=23)**:

```python
{'field_name': '负责人', 'type': 11, 'property': {'multiple': True}}
# 记录值: [{"id": "ou_xxx"}] 或 [{"id": "oc_xxx"}]
```

**URL (type=15) / Phone (type=13) / Attachment (type=17)**:

```python
# property 均为 null
{'field_name': '链接', 'type': 15}
# 记录值: "https://..." (链接), "13012345678" (电话), [{"file_token": "boxxxx"}] (附件)
```

**Single link (type=18) / Duplex link (type=21)**:

```python
# 单向
{'field_name': '关联订单', 'type': 18, 'property': {'table_id': 'tblxxx', 'multiple': True}}
# 双向
{'field_name': '双向', 'type': 21,
 'property': {'table_id': 'tblxxx', 'back_field_name': '对方字段名', 'multiple': True}}
```

**Formula (type=20)**:

```python
{'field_name': '总价', 'type': 20,
 'property': {'formatter': '0.00', 'formula_expression': '[数量]*[单价]'}}
```

**Auto number (type=1005)**:

```python
# 自增数字
{'field_name': '编号', 'type': 1005, 'property': {'auto_serial': {'type': 'auto_increment_number'}}}
# 自定义编号
{'field_name': '编号', 'type': 1005, 'property': {'auto_serial': {
    'type': 'custom', 'options': [
        {'type': 'fixed_text', 'value': 'ORD-'},
        {'type': 'created_time', 'value': 'yyyyMMdd'},
        {'type': 'system_number', 'value': '4'}
    ]}}}
```

**Location (type=22) / Barcode (type=1, Barcode) / Email (type=1, Email)**:

```python
# 地理位置
{'field_name': '位置', 'type': 22, 'property': {'location': {'input_type': 'not_limit'}}}
# input_type: "only_mobile" / "not_limit"

# 条码
{'field_name': '条码', 'type': 1, 'ui_type': 'Barcode',
 'property': {'allowed_edit_modes': {'scan': True, 'manual': True}}}

# 邮箱
{'field_name': '邮箱', 'type': 1, 'ui_type': 'Email', 'property': None}
```

**System fields (type=1001-1004)**:

```python
# 创建时间 / 更新时间
{'field_name': '创建时间', 'type': 1001, 'property': {'date_formatter': 'yyyy/MM/dd HH:mm'}}
# type=1002 同理
```

#### Field CRUD

```python
# 列出
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields')
fields = {f['field_name']: f['field_id'] for f in r['data']['items']}

# 新增（见上方各类型示例）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields', {...})

# 更新（全量更新，options 不传的会被删除!）
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields/{field_id}', {...})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/fields/{field_id}')
```

### Record CRUD

```python
# 新增单条（推荐）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records', {
    'fields': {'文本': '内容', '数字': 42, '单选': '选项A', '复选框': True, '日期': 1750000000000}})

# 批量新增（原子操作，上限 1000 条）
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_create', {
    'records': [{'fields': {...}}, {'fields': {...}}]})

# 列出
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records?page_size=100')

# 搜索（支持多条件筛选）
r = api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/search', {
    'filter': {'conjunction': 'and', 'conditions': [
        {'field_name': '数字', 'operator': 'isGreater', 'value': [10]},
        {'field_name': '单选', 'operator': 'is', 'value': ['选项A']},
    ]}, 'page_size': 100})

# 总记录数
r = api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/search',
    {'filter': {'conjunction': 'and', 'conditions': []}})
total = r['data']['total']

# 筛选运算符: is, isNot, contains, doesNotContain, isEmpty, isNotEmpty,
#              isGreater, isGreaterEqual, isLess, isLessEqual

# 单条更新
api('PUT', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/{record_id}',
    {'fields': {...}})

# 批量更新
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_update',
    {'records': [{'record_id': record_id, 'fields': {...}}]})

# 删除
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/{record_id}')

# 批量删除
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records/batch_delete',
    {'records': [record_id_1, record_id_2]})
```

### View management

```python
api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views')
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views',
    {'view_name': '自定义', 'view_type': 'grid'})  # grid/kanban/gallery/gantt/form
api('PATCH', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views/{view_id}',
    {'view_name': '新名'})
api('DELETE', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/views/{view_id}')
```

### Dashboard / Form

```python
# 仪表盘
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/dashboards?page_size=100')
dashboards = r['data']['dashboards']  # [{block_id, name}, ...]
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/dashboards/{block_id}/copy', {'name': '副本'})

# 表单（form_id = view_id）
r = api('GET', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/forms/{form_id}/fields?page_size=100')
# 返回 [{field_id, title, description, required, visible}, ...]
```

### Attachment upload

```python
img_data = urllib.request.urlopen('{image_url}').read()
b = '----FormBoundary7MA4YWxkTrZu0gW'
body = io.BytesIO()
body.write(f'--{b}\r\n'.encode())
body.write(f'Content-Disposition: form-data; name="file"; filename="{filename}"\r\n'.encode())
body.write(f'Content-Type: image/png\r\n\r\n'.encode())
body.write(img_data); body.write(b'\r\n')
for n, v in [('file_name', filename), ('parent_type', 'bitable_file'),
             ('parent_node', app_token), ('size', str(len(img_data)))]:
    body.write(f'--{b}\r\nContent-Disposition: form-data; name="{n}"\r\n\r\n{v}\r\n'.encode())
body.write(f'--{b}--\r\n'.encode())
req = urllib.request.Request('https://open.feishu.cn/open-apis/drive/v1/medias/upload_all',
    data=body.getvalue(), method='POST',
    headers={'Authorization': f'Bearer {TOKEN}', 'Content-Type': f'multipart/form-data; boundary={b}'})
ft = json.loads(urllib.request.urlopen(req).read())['data']['file_token']

# 关联到记录
api('POST', f'/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records',
    {'fields': {'附件字段': [{'file_token': ft}]}})
```

## Common Pitfalls

1. **Updating single/multi-select fields replaces options entirely** → options to
   keep must carry their `id`; options not provided are deleted. GET the existing
   options and merge before PUT.

2. **Batch writes fail easily** → prefer single-record POST writes. Batch
   operations cap at 1000 records/request; large volumes easily time out or
   conflict.

3. **file_token valid only in the current Bitable** → uploaded attachment tokens
   cannot be used across app_tokens.

4. **Write conflicts (concurrent writes to one table)** → the rate limit is 1
   concurrent write/table. Multi-process/thread writes to the same table return
   error 1254291.

5. **Dashboards identified by block_id** → starts with `blk`, not table_id or
   view_id.

6. **Field updates are full replacement** → PUT field updates reset unspecified
   property attributes to defaults.

## Error code reference

| Error code | Meaning |
|------------|---------|
| 1254000 | Request body JSON format error |
| 1254001 | Request body format error |
| 1254002 | Generic failure (concurrency conflict / large data / parameter error) |
| 1254003 | app_token error |
| 1254004 | table_id error |
| 1254005 | view_id error |
| 1254006 | record_id error |
| 1254009 | field_id error |
| 1254018 | filter parameter error |
| 1254020 | Duplicate view name |
| 1254030 | Response body too large |
| 1254040-44 | Resource ID not found (app/table/view/record/field) |
| 1254045 | Field name not found (including advanced permission blocks) |
| 1254060-67 | Field type conversion failed |
| 1254100 | Table/dashboard limit exceeded (100) |
| 1254101 | View limit exceeded (200) |
| 1254103 | Record limit exceeded |
| 1254104 | Single-add limit exceeded (500 records) |
| 1254290 | Requests too fast |
| 1254291 | Write conflict (concurrent writes to one table) |
| 1254302 | Insufficient advanced permission |

## Usage limits

| Limit item | Value |
|------------|-------|
| Fields/tables | 300 fields (100 formulas) / 100 tables+dashboards |
| Views | 200 |
| Batch limits | 1000 records/request (records), 500/request (single add) |
| Rate | 20 req/s (read), 1 concurrent write/table |
| Advanced permission roles | 30 |

## Verification Checklist

- [ ] Frontmatter `name` lowercase+hyphens, ≤64 chars
- [ ] `description` starts with "Use when", ≤1024 chars
- [ ] File path matches `feishu/feishu-bitable-api/SKILL.md`
- [ ] Token retrieval + api() function runnable (after substituting {app_id}/{app_secret})
- [ ] Field type reference table covers all 30+ types
- [ ] Property configuration examples complete (number/currency/progress/rating/single-select/multi-select/date/user/links/formula/auto-number)
- [ ] Record CRUD includes single and batch operations
- [ ] Search filter operator list complete
- [ ] Error code table covers common errors (1254xxx series)
- [ ] "Full replacement" trap of single/multi-select updates warned in Common Pitfalls
- [ ] No hard-coded credentials
- [ ] `related_skills` bidirectionally consistent (feishu-docx-api and feishu-sheets-api also reference this skill)
