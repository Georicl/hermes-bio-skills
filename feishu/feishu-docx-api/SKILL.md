---
name: feishu-docx-api
description: >
  Use when creating or editing Feishu cloud documents (docx) via OpenAPI — supports headings,
  paragraphs, lists, tables, images, code blocks, dividers, columns, equations, file attachments,
  and collaborator management. Also covers Bitable (multi-dimensional table) creation within documents.
version: 1.0.0
author: Hermes Agent
license: MIT
metadata:
  hermes:
    tags: [feishu, docx, document, cloud, bitable, openapi]
    related_skills: [feishu-bitable-api, feishu-sheets-api]
---

# Feishu Docx API — 云文档创建与编辑

## Overview

通过飞书 OpenAPI 创建带富文本格式的云文档（docx）。支持全部已验证可用的 block 类型（文本、标题、列表、代码块、引用、待办、分割线、分栏、表格、图片、文件附件、公式），以及图片上传三步法、表格分步创建、协作者权限管理和多维表格（Bitable）基础操作。

核心价值：Agent 可据此技能自主完成从"创建空白文档"到"填充完整富文本内容"的全流程，无需查阅飞书官方文档。

## When to Use

- 用户要求创建飞书云文档 / docx 文档
- 需要向飞书文档中写入富文本内容（标题、段落、列表、代码块、表格等）
- 需要在文档中插入图片或文件附件
- 需要管理文档协作者权限
- 需要在文档中嵌入多维表格（Bitable）

**不适用于：**
- 操作多维表格的字段/记录/视图等深度功能 → 使用 `feishu-bitable-api`
- 操作电子表格（类 Excel） → 使用 `feishu-sheets-api`
- 发送飞书消息（IM） → 不在本技能范围

**安全约束：**
- 不在代码中硬编码 `{app_id}` 和 `{app_secret}`，必须向用户索取
- 不主动删除文档或转让所有权（需用户明确授权）
- Token 有效期 2 小时，缓存复用，过期自动刷新

## Input

| 参数 | 说明 | 必填 |
|------|------|------|
| `{app_id}` | 飞书应用 App ID | 是 |
| `{app_secret}` | 飞书应用 App Secret | 是 |
| `{doc_title}` | 文档标题 | 创建时需要 |
| `{block_content}` | 要写入的块内容（文本/标题/列表等） | 写入时需要 |
| `{image_path_or_url}` | 图片本地路径或远程 URL | 插入图片时需要 |
| `{collaborator_open_id}` | 协作者 open_id | 管理权限时需要 |

## Output

| 产出 | 说明 |
|------|------|
| `document_id` | 创建的文档 ID（同时也是根块 block_id） |
| 飞书文档 URL | 文档访问链接 |
| 各 block 的 `block_id` | 后续编辑/删除时使用 |

## One-Shot Recipe

### Token 初始化

```python
import json, urllib.request, io

APP_ID = '{app_id}'
APP_SECRET = '{app_secret}'

def get_token():
    url = 'https://open.feishu.cn/open-apis/auth/v3/tenant_access_token/internal'
    data = json.dumps({'app_id': APP_ID, 'app_secret': APP_SECRET}).encode()
    req = urllib.request.Request(url, data=data, headers={'Content-Type': 'application/json'})
    return json.loads(urllib.request.urlopen(req).read())['tenant_access_token']

token = get_token()
h = {'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'}
```

### 决策路由

| 用户需求 | 处理路径 | 关键 API |
|---------|---------|---------|
| 创建文档 | → 创建文档 | POST /docx/v1/documents |
| 添加文本/标题/列表等 | → 文本类 Block | POST .../blocks/{bid}/children |
| 添加分割线/分栏 | → 布局类 Block | 同上 |
| 添加表格 | → 表格（三步法） | 创建空表 → 填 cell → 插行 |
| 添加图片 | → 图片（三步法） | 创建空块 → 上传 → replace_image |
| 添加文件附件 | → 文件附件（三步法） | 创建空块 → 上传 → replace_file |
| 管理协作者 | → 协作者管理 | POST/DELETE .../permissions/.../members |
| 创建多维表格 | → Bitable | POST /bitable/v1/apps |
| 其他/不明确 | → 拒绝并建议 | 提示使用正确的技能 |

### 创建文档

```python
url = 'https://open.feishu.cn/open-apis/docx/v1/documents'
data = json.dumps({'title': '{doc_title}'}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
result = json.loads(urllib.request.urlopen(req).read())
doc_id = result['data']['document']['document_id']
# document_id 同时也是根块（Page block）的 block_id
```

### 通用创建子块函数

```python
def create_children(doc_id, children, block_id=None):
    """在 block_id 下创建子块。block_id 默认=doc_id（根块）"""
    bid = block_id or doc_id
    url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{bid}/children'
    data = json.dumps({'children': children, 'index': -1}).encode()
    req = urllib.request.Request(url, data=data, method='POST',
        headers={'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'})
    return json.loads(urllib.request.urlopen(req).read())
```

### 文本类 Block

**段落 (Text, block_type=2)** — 支持 bold/italic/underline/strikethrough/link：

```python
create_children(doc_id, [{
    'block_type': 2,
    'text': {
        'elements': [
            {'text_run': {'content': '粗体 ', 'text_element_style': {'bold': True}}},
            {'text_run': {'content': '斜体 ', 'text_element_style': {'italic': True}}},
            {'text_run': {'content': '链接', 'text_element_style': {
                'link': {'url': 'https://www.feishu.cn'}
            }}},
            {'text_run': {'content': ' 普通文字', 'text_element_style': {}}},
        ],
        'style': {}
    }
}])
```

**标题 H1/H2/H3 (block_type=3/4/5)**：

```python
# H1=3, H2=4, H3=5
create_children(doc_id, [{
    'block_type': 3,
    'heading1': {
        'elements': [{'text_run': {'content': '一级标题', 'text_element_style': {'bold': True}}}],
        'style': {}
    }
}])
```

**无序列表 (block_type=12) / 有序列表 (block_type=13)**：

```python
create_children(doc_id, [
    {'block_type': 12, 'bullet': {
        'elements': [{'text_run': {'content': '无序项', 'text_element_style': {}}}], 'style': {}}},
    {'block_type': 13, 'ordered': {
        'elements': [{'text_run': {'content': '有序项', 'text_element_style': {}}}], 'style': {}}},
])
```

**代码块 (block_type=14)**：

```python
create_children(doc_id, [{
    'block_type': 14,
    'code': {
        'elements': [{'text_run': {'content': "print('hello')", 'text_element_style': {}}}],
        'style': {'language': 1, 'wrap': True}
    }
}])
```

**引用 (block_type=15) / 待办 (block_type=17)**：

```python
create_children(doc_id, [
    {'block_type': 15, 'quote': {
        'elements': [{'text_run': {'content': '引用文字', 'text_element_style': {}}}], 'style': {}}},
    {'block_type': 17, 'todo': {
        'elements': [{'text_run': {'content': '待办项', 'text_element_style': {}}}],
        'style': {'done': False}}},
])
```

**公式（内嵌在文本中）**：

```python
create_children(doc_id, [{
    'block_type': 2,
    'text': {
        'elements': [{'equation': {'content': 'E=mc^2', 'text_element_style': {}}}],
        'style': {}
    }
}])
```

### 布局类 Block

**分割线 (block_type=22)**：

```python
create_children(doc_id, [{'block_type': 22, 'divider': {}}])
```

**分栏 (block_type=24)**：

```python
result = create_children(doc_id, [{'block_type': 24, 'grid': {'column_size': 2}}])
col_ids = result['data']['children'][0]['children']  # [col1_id, col2_id]

for col_id in col_ids:
    create_children(doc_id, [{
        'block_type': 2,
        'text': {'elements': [{'text_run': {'content': '栏内容', 'text_element_style': {}}}], 'style': {}}
    }], block_id=col_id)
```

### 表格 (block_type=31) — 三步法

**不能直接在 table 块里写内容！** 必须：创建空表 → 取 cell block_id → 往 cell 加子块。

```python
# Step 1: 创建空表（1行2列）
result = create_children(doc_id, [{
    'block_type': 31,
    'table': {'property': {'row_size': 1, 'column_size': 2}}
}])
table_id = result['data']['children'][0]['block_id']
cell_ids = result['data']['children'][0]['children']  # 按左→右、上→下顺序

# Step 2: 往每个 cell 填内容
for cell_id in cell_ids:
    create_children(doc_id, [{
        'block_type': 2,
        'text': {'elements': [{'text_run': {'content': '内容', 'text_element_style': {}}}], 'style': {}}
    }], block_id=cell_id)

# Step 3: 插入行（插入后需重新获取 block 信息以获取新 cell ID）
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{table_id}'
patch_data = json.dumps({'insert_table_row': {'row_index': 1}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### 图片 (block_type=27) — 三步法

```python
# Step 1: 创建空图片块
result = create_children(doc_id, [{'block_type': 27, 'image': {}}])
image_id = result['data']['children'][0]['block_id']

# Step 2: 上传图片到飞书云盘
image_bytes = open('{image_path}', 'rb').read()  # 或 urllib.request.urlopen(url).read()
filename = 'image.png'
mime_type = 'image/png'
boundary = '----FormBoundary7MA4YWxkTrZu0gW'
body = io.BytesIO()
body.write(f'--{boundary}\r\n'.encode())
body.write(f'Content-Disposition: form-data; name="file"; filename="{filename}"\r\n'.encode())
body.write(f'Content-Type: {mime_type}\r\n\r\n'.encode())
body.write(image_bytes)
body.write(b'\r\n')
for name, value in [('file_name', filename), ('parent_type', 'docx_image'),
                     ('parent_node', image_id), ('size', str(len(image_bytes)))]:
    body.write(f'--{boundary}\r\n'.encode())
    body.write(f'Content-Disposition: form-data; name="{name}"\r\n\r\n{value}\r\n'.encode())
body.write(f'--{boundary}--\r\n'.encode())

upload_url = 'https://open.feishu.cn/open-apis/drive/v1/medias/upload_all'
req = urllib.request.Request(upload_url, data=body.getvalue(), method='POST',
    headers={'Authorization': f'Bearer {token}', 'Content-Type': f'multipart/form-data; boundary={boundary}'})
file_token = json.loads(urllib.request.urlopen(req).read())['data']['file_token']

# Step 3: 设置图片 token
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{image_id}'
patch_data = json.dumps({'replace_image': {'token': file_token}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### 文件附件 (block_type=23)

```python
# Step 1: 创建空文件块（返回的是 View block，其 children[0] 才是 File block）
result = create_children(doc_id, [{'block_type': 23, 'file': {'token': ''}}])
view_block = result['data']['children'][0]
file_id = view_block['children'][0]  # 真正的 File block ID

# Step 2: 上传文件（同图片上传，修改 parent_type='docx_file', parent_node=file_id）
# ... (multipart upload, 同图片上传逻辑)

# Step 3: replace_file
url = f'https://open.feishu.cn/open-apis/docx/v1/documents/{doc_id}/blocks/{file_id}'
patch_data = json.dumps({'replace_file': {'token': file_token}}).encode()
req = urllib.request.Request(url, data=patch_data, method='PATCH', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

### 协作者权限管理

```python
# 添加协作者
url = f'https://open.feishu.cn/open-apis/drive/v1/permissions/{doc_id}/members?type=docx'
data = json.dumps({
    'member_type': 'openid',
    'member_id': '{collaborator_open_id}',
    'perm': 'full_access'  # full_access / edit / view
}).encode()
req = urllib.request.Request(url, data=data, method='POST',
    headers={'Content-Type': 'application/json; charset=utf-8', 'Authorization': f'Bearer {token}'})
json.loads(urllib.request.urlopen(req).read())

# 删除协作者
url = f'https://open.feishu.cn/open-apis/drive/v1/permissions/{doc_id}/members/{member_id}?type=docx'
req = urllib.request.Request(url, method='DELETE', headers={'Authorization': f'Bearer {token}'})
json.loads(urllib.request.urlopen(req).read())
```

### Bitable 基础创建

```python
# 创建多维表格
url = 'https://open.feishu.cn/open-apis/bitable/v1/apps'
data = json.dumps({'name': '表格名称'}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
app_token = json.loads(urllib.request.urlopen(req).read())['data']['app']['app_token']

# 添加数据表（含字段）
url = f'https://open.feishu.cn/open-apis/bitable/v1/apps/{app_token}/tables'
data = json.dumps({
    'table': {
        'name': '表名',
        'fields': [
            {'field_name': '字段1', 'type': 1},   # 1=文本
            {'field_name': '字段2', 'type': 2},   # 2=数字
            {'field_name': '字段3', 'type': 5},   # 5=日期
        ]
    }
}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
json.loads(urllib.request.urlopen(req).read())

# 写入记录（推荐单条 POST，批量容易失败）
url = f'https://open.feishu.cn/open-apis/bitable/v1/apps/{app_token}/tables/{table_id}/records'
data = json.dumps({
    'fields': {'字段1': '值1', '字段2': 123, '字段3': '2025-01-01'}
}).encode()
req = urllib.request.Request(url, data=data, method='POST', headers=h)
json.loads(urllib.request.urlopen(req).read())
```

## 图片尺寸建议

插入或生成图片时，按用途选择推荐尺寸，上传前需预处理（缩放/裁剪）到目标尺寸：

| 用途 | 推荐宽度 (px) | 推荐高度 (px) | 说明 |
|------|-------------|-------------|------|
| 行内小图（图标、logo） | 200-400 | 200-400 | 与正文混排，不宜过大 |
| 段落配图 | 600-800 | 400-600 | 文档正文中的说明图 |
| 全宽横幅图 | 900-1200 | 300-500 | 文档顶部或章节分隔 |
| 数据图表（柱状图/折线图） | 800 | 500-600 | 保持 4:3 或 16:10 比例 |
| 截图/代码截图 | 800-1000 | 按内容自适应 | 宽度不超过 1000px |

**注意**：docx 图片块不支持 API 层面的 width/height 参数，图片以原始像素渲染。必须在上传前将图片缩放到目标尺寸。

```python
# 示例：上传前缩放图片（需要 Pillow）
from PIL import Image
import io

def resize_image(image_path, max_width=800, max_height=600):
    img = Image.open(image_path)
    img.thumbnail((max_width, max_height), Image.LANCZOS)
    buf = io.BytesIO()
    img.save(buf, format='PNG')
    return buf.getvalue()

image_bytes = resize_image('{image_path}', max_width=800, max_height=600)
```

## Common Pitfalls

1. **表格不能直接写内容** → 必须走"创建空表 → 获取 cell block_id → 往 cell 加子块"三步路径。直接在 table 块的 elements 里写内容会被忽略或报错。

2. **图片必须三步创建** → 不能一步创建带图的块。必须：创建空 image 块 → 上传素材获取 file_token → PATCH replace_image。

3. **图片以原始像素渲染** → docx 图片块不支持 API 层面的 width/height 参数。上传前必须将图片预处理到推荐尺寸（参见"图片尺寸建议"章节），否则大图会撑破版面。

4. **文件块返回的是 View block** → `create_children` 返回的 block_type=23 的块是 View block，真正的 File block 在其 `children[0]`。replace_file 要用 File block 的 ID。

5. **Token 过期** → tenant_access_token 有效期仅 2 小时。长时间操作需缓存 token 并在过期前刷新。

6. **频率限制** → 更新块接口限制 3 次/秒/应用。批量创建块时每批最多 50 个 block，嵌套块最多 1000 个。

7. **分栏/表格自动生成空白块** → Grid 每栏、Table 每个空 cell 会自动生成空 Text 块，填内容后可能需要删除这些空白块。

8. **插入表格行/列后不返回新 cell ID** → 需要再次 GET block 信息获取新的 cell block_id。

9. **Callout (18) / Task (19) 不可用** → 返回 HTTP 400 invalid param。@mention 跨 app open_id 不通用。

## Verification Checklist

- [ ] Frontmatter `name` 为小写+连字符，≤64 字符
- [ ] `description` 以 "Use when" 开头，≤1024 字符
- [ ] 文件路径匹配 `feishu/feishu-docx-api/SKILL.md`
- [ ] Token 获取代码可运行（替换 {app_id}/{app_secret} 后）
- [ ] 创建文档返回 document_id
- [ ] 各 block_type 编号正确（Text=2, H1=3, H2=4, H3=5, Bullet=12, Ordered=13, Code=14, Quote=15, Todo=17, Divider=22, Grid=24, Image=27, File=23, Table=31）
- [ ] 表格创建走三步路径（空表 → cell → 子块）
- [ ] 图片创建走三步路径（空块 → 上传 → replace_image）
- [ ] 图片上传前已按用途缩放到推荐尺寸（参见"图片尺寸建议"章节）
- [ ] 文件附件使用 File block ID（非 View block ID）进行 replace
- [ ] 协作者权限 API 的 `type=docx` 查询参数已包含
- [ ] 无硬编码凭据（APP_ID/APP_SECRET 使用占位符）
- [ ] `related_skills` 双向一致（feishu-bitable-api 和 feishu-sheets-api 也引用了本技能）
