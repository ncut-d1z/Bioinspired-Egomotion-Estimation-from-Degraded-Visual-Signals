"""Generate the numbered bibliography and both README tables. Python 3.9+."""
import argparse
import collections
from datetime import date
import json
import re
import sys
import unicodedata
from pathlib import Path
from urllib.parse import urlparse

ROOT = Path(__file__).resolve().parents[1]
GROUPS = {
    'human': '人类知觉与多感官整合', 'insect': '昆虫视觉与神经编码',
    'bionic': '仿生计算、机器人和神经形态视觉', 'feature': '局部特征、跟踪与匹配',
    'flow': '稠密光流与评价', 'blur': '模糊建模与图像复原',
    'enhance': '增强、去模糊与定位', 'geometry': '自运动几何与法向光流',
    'systems': '导航、里程计与系统实现', 'statistics': '统计误差与评测基准',
}
CUTOFF = date(2026, 12, 30)
YEAR = CUTOFF.year
KEY = r'[a-z]+[0-9]+'
COLS = ('序号', '文献题名', '作者或发明人', '出版信息或申请人', '引用目的', 'DOI 或专利号', 'PDF 下载链接')


def check_terminology(path, text):
    # Allow for source line breaks inside a Chinese term.
    rules = (
        (r'法\s*向\s*流', '请使用“法向光流”全称'),
        (r'视\s*流', '请统一使用“光流”'),
        (r'几\s*何\s*光\s*流\s*场', '描述场景点投影速度分布时请使用“运动场”'),
    )
    for pattern, advice in rules:
        if re.search(pattern, text):
            raise ValueError(f'{path} {advice}')
    # Check bilingual labels in both formats, preserving titles and quoted usage.
    labels = {'法向光流': 'normal flow', '运动场': 'motion field',
              '光流场': 'flow field', '光流': 'optic flow'}
    pattern = r'(' + '|'.join(labels) + r')\s*[（(]([a-zA-Z\s]+)[）)]'
    for cn, label in re.findall(pattern, text):
        if ' '.join(label.split()).lower() != labels[cn]:
            raise ValueError(f'{path} “{cn}”的英文请使用 {labels[cn]}')
    if path.endswith('.tex') and path != 'references.tex':
        for pattern, term in ((r'\bnormal\s+optic(?:al)?\s+flows?\b', 'normal flow'),
                              (r'\boptic(?:al)?\s+flow\s+fields?\b', 'flow field'),
                              (r'\boptical\s+flow\b', 'optic flow')):
            if re.search(pattern, text, re.I):
                raise ValueError(f'{path} 正文请统一使用 {term}')


def cited():
    src = (ROOT / 'main.tex').read_text(encoding='utf-8')
    check_terminology('main.tex', src)
    for entry in ('opening.tex', 'clean.tex'):
        check_terminology(entry, (ROOT / entry).read_text(encoding='utf-8'))
    parts = re.findall(r'\\input\{(sections/[^}]+)\}', src)
    sections = []
    for part in parts:
        source = (ROOT / (part + '.tex')).read_text(encoding='utf-8')
        section = re.sub(r'(?<!\\)%[^\n]*', '', source)
        if part == 'sections/abstract':
            # Only the accepted, plain-text revisions enter the counts and citations.
            section = re.sub(r'\\reviewDel\{[^{}]*\}', '', section)
            section = re.sub(r'\\reviewAdd\{([^{}]*)\}', r'\1', section)
            if re.search(r'\\review(?:Del|Add)\b', section):
                raise ValueError('摘要修订命令须包围无嵌套花括号的文字')
        check_terminology(part + '.tex', section)
        sections.append(section)
    plain = '\n'.join(sections)
    if re.search(r'\\(?:sub)?paragraph\b|\\nocite\b', plain):
        raise ValueError('不使用四级标题或隐式引用')
    keys = [k.strip() for group in re.findall(r'\\cite\{([^}]+)\}', plain)
            for k in group.split(',')]
    if re.search(r'散焦|离焦|\\hline\b', plain):
        raise ValueError('检查正文中的术语和三线表')
    labels = re.findall(r'\\label\{([^}]+)\}', plain)
    refs = set(re.findall(r'\\(?:eq)?ref\{([^}]+)\}', plain))
    if len(labels) != len(set(labels)) or refs.difference(labels):
        raise ValueError(f'标签重复或交叉引用未定义 {refs.difference(labels)}')
    uncited = {k for k in labels if k.startswith(('fig:', 'tab:'))} - refs
    if uncited:
        raise ValueError(f'图表未在正文中引用 {sorted(uncited)}')
    counts = {'HAN': len(re.findall(r'[\u4e00-\u9fff]', plain)),
              'FIGURES': sum(k.startswith('fig:') for k in labels),
              'TABLES': sum(k.startswith('tab:') for k in labels)}
    return list(dict.fromkeys(keys)), counts


def validate(rows, keys):
    seen = {k: set() for k in ['key', 'doi', 'title']}
    patent_ids = set()
    for row in rows:
        k = row['key']
        for field in ('key', 'title', 'authors', 'venue', 'note', 'year', 'kind', 'url'):
            if not row[field]:
                raise ValueError(f'{k} missing {field}')
        if row['group'] not in GROUPS or row['kind'] not in {'J','C','M','D','R','P','EB/OL','DB/OL'}:
            raise ValueError(f'{k} 分类或文献类型无效')
        if not re.fullmatch(KEY, k):
            raise ValueError(f'无效引用键 {k}')
        status = row.get('pdf_status', 'entry' if row['pdf'] else 'portal')
        if status not in ('entry', 'signature', 'portal') or (status == 'portal') == bool(row['pdf']):
            raise ValueError(f'{k} PDF 链接状态与地址不符')
        if row.get('access_url') and not row.get('access_label'):
            raise ValueError(f'{k} 缺少入口说明')
        for field in ('url', 'pdf', 'access_url', 'grant_url'):
            if field in ('access_url', 'grant_url') and not row.get(field):
                continue
            if not row[field] and field == 'pdf':
                continue
            url = urlparse(row[field])
            if url.scheme != 'https' or not url.netloc or re.search(r'\s', row[field]):
                raise ValueError(f'{k} 无效 URL {row[field]}')
        if row['kind'] == 'P':
            if not row.get('patent_number') or not row.get('publication_date'):
                raise ValueError(f'{k} 专利记录缺少文献号或公布日期')
            if bool(row.get('grant_number')) != bool(row.get('grant_url')):
                raise ValueError(f'{k} 补充授权号时须同时给出对应链接')
            for number in filter(None, (row['patent_number'], row.get('grant_number'))):
                if number in patent_ids:
                    raise ValueError(f'{k} 专利文献号重复 {number}')
                patent_ids.add(number)
            published = date.fromisoformat(row['publication_date'])
            if published.year != row['year'] or published > CUTOFF:
                raise ValueError(f'{k} 专利公开日无效')
        if row['kind'] == 'EB/OL':
            if not re.fullmatch(r'v[1-9][0-9]*', row['version']) or date.fromisoformat(row['version_date']) > CUTOFF:
                raise ValueError(f'{k} 预印本版本或日期无效')
        if row['year'] > YEAR and (not row.get('online_date') or date.fromisoformat(row['online_date']) > CUTOFF):
            raise ValueError(f'{k} 跨年条目需注明已核实的在线日期')
        if row['doi'] and not re.fullmatch(r'10\.\d{4,9}/\S+', row['doi']):
            raise ValueError(f'{k} DOI 格式错误')
        for field in seen:
            value = row[field].casefold()
            if field == 'title':
                value = re.sub(r'\W+', '', unicodedata.normalize('NFKC', value))
                # Distinct applications can share a title. Both publication and grant
                # numbers are checked independently against patent_ids above.
                if row['kind'] == 'P':
                    value = (value, row['patent_number'])
            if value and value in seen[field]:
                raise ValueError(f'{k} 重复 {field} {value}')
            seen[field].add(value)
    if seen['key'] != set(keys):
        raise ValueError(f"缺记录 {set(keys)-seen['key']}，未引用 {seen['key']-set(keys)}")


def tex(s):
    special = {'&':r'\&', '%':r'\%', '_':r'\_', '#':r'\#', '$':r'\$',
               '{':r'\{','}':r'\}', 'μ':r'$\mu$', '×':r'$\times$'}
    return ''.join(special.get(ch, ch) for ch in s)


def tex_title(title):
    # Keep searchable plain-text titles in the metadata and typeset function spaces.
    value = tex(title)
    value = re.sub(r'\b([LH])p\b', r'$\1^p$', value)
    return value.replace('C0,1 coefficients', r'$C^{0,1}$ coefficients')


def name(full):
    if re.search(r'[\u4e00-\u9fff]', full):
        return full
    p = full.split()
    suffix = ' ' + p.pop() if p[-1].strip('.').lower() in {'jr', 'sr', 'ii', 'iii'} else ''
    # Retain compound family names as credited in the publications.
    if full in {'Elisa Martínez Marroquín', 'Carme Torras Genís', 'Barmak Honarvar Shakibaei'}:
        return ' '.join(p[1:]).upper() + ' ' + p[0][0]
    last = [p.pop()]
    while p and p[-1].lower() in {'da','de','der','den','del','van','von','la','di','dos','do','du'}:
        last.insert(0,p.pop())
    initials = ['-'.join(z[0].upper() for z in v.split('-') if z)
                for word in p for v in word.split('.') if v]
    return (' '.join(last).upper() + ' ' + ' '.join(initials)).strip() + suffix


def bibliography(rows):
    out = [r'% Generated by tools/sync.py from literature.json. Edit the source records.',
           r'\begin{thebibliography}{' + str(len(rows)) + '}',
           r'\setlength{\itemsep}{2.5bp}\setlength{\parskip}{0pt}']
    for r in rows:
        people = [s.strip() for s in r['authors'].split(';') if s.strip()]
        a = ', '.join(map(name, people[:3]))
        if len(people) > 3:
            a += ', 等' if re.search(r'[\u4e00-\u9fff]', a) else ', et al'
        link = r['url'] if r['kind'] == 'EB/OL' or not r['doi'] else 'https://doi.org/' + r['doi']
        title = r'\href{' + link.replace('%',r'\%').replace('#',r'\#') + '}{' + tex_title(r['title']) + '}'
        kind = r['kind']
        # Only convert standalone page ranges. Article and report IDs keep their hyphens.
        det = r['details']
        if kind in {'J', 'C', 'M'}:
            det = re.sub(r'(^|, )(\d+)-(\d+)$', r'\1\2–\3', det)
        venue = r['venue']
        year = r['year']
        if kind == 'J':
            det = det.replace(', ', ': ', 1)
            imprint = f'. {venue}, {year}, {det}'
        elif kind in {'C', 'M'}:
            imprint = f'// {venue}, {year}' + (f': {det}' if det else '')
        elif kind == 'D':
            imprint = f". {r['place']}: {venue}, {year}. {det}"
        elif kind == 'P':
            imprint = f". {venue}, {r['patent_number']}, {r['publication_date']}"
            if r.get('grant_number'):
                imprint += f". 授权号 {r['grant_number']}"
        elif kind == 'EB/OL':
            accessed = r.get('access_date', CUTOFF.isoformat())
            imprint = f". arXiv:{det}{r['version']} ({r['version_date']}) [{accessed}]"
        else:
            imprint = f'. {venue}, {year}' + (f', {det}' if det else '')
        if r.get('online_date'):
            imprint += f". 在线发表 {r['online_date']}"
        out.append(r'\bibitem{' + r['key'] + '} ' + tex(a.rstrip('.')) + '. ' + title +
                   f'[{kind}]' + tex(imprint.rstrip('.')) + '.')
    return '\n'.join(out + [r'\end{thebibliography}', ''])


def clean(s):
    return s.replace('|',r'\|').replace('\n',' ').replace('<','&lt;').replace('>','&gt;')


def link(s, url):
    url = url.replace('(', '%28').replace(')', '%29')
    s = clean(s).replace('[',r'\[').replace(']',r'\]').replace('_',r'\_')
    return '[' + s + '](' + url + ')'


def table(pairs, core=False):
    heading = list(COLS)
    if core:
        heading[4] = '精读目的与核查重点'
    buff = ['| ' + ' | '.join(heading) + ' |', '|---:|---|---|---|---|---|---|']
    for i, r in pairs:
        doi = link(r['doi'], 'https://doi.org/'+r['doi']) if r['doi'] else '未核实'
        if r['pdf']:
            pdf = link('PDF' if r.get('pdf_status') == 'signature' else 'PDF 入口', r['pdf'])
        elif r.get('access_url'):
            pdf = link(r['access_label'], r['access_url']) + '<br>未核实直链'
        else:
            pdf = '未核实直链'
        publication = f"{r['venue']}, {r['year']}" + (', '+r['details'] if r['details'] else '')
        if r['kind'] == 'D':
            publication = f"{r['place']}: {r['venue']}, {r['year']}. {r['details']}"
        elif r['kind'] == 'P':
            event = '授权公告日' if re.search(r'B\d?$', r['patent_number']) else '申请公开日'
            publication = f"{r['venue']}，{event} {r['publication_date']}"
            doi = link(r['patent_number'], r['url'])
            if r.get('grant_number'):
                doi += '<br>' + link(r['grant_number'], r['grant_url'])
        elif r['kind'] == 'EB/OL':
            publication = (f"arXiv:{r['details']}{r['version']}（预印本，{r['year']} 年首发，"
                           f"所引版本 {r['version_date']}）")
        note = r['core'] if core else r['note']
        values = [str(i), link(r['title'],r['url']),clean(r['authors'].replace('; ','；')),
                  clean(publication), '**'+GROUPS[r['group']]+'**<br>'+clean(note), doi, pdf]
        buff.append('| '+' | '.join(values)+' |')
    return '\n'.join(buff)


def readme(rows, counts_in_text):
    numbered = list(enumerate(rows,1))
    first = ['b30','h01','h03','h30','h31','h29','b01','b10','b36','f44','g33','g35','g36','g34','g24','g39','g37','g38','g19','g16','d39','d28','f28']
    rank = {key:i for i,key in enumerate(first)}
    core = sorted(((i,r) for i,r in numbered if r['core']),
                  key=lambda p: (rank.get(p[1]['key'],100),
                                 list(GROUPS).index(p[1]['group']),p[0]))
    def recent(r):
        return YEAR-4 <= r['year'] <= YEAR
    ct = collections.Counter(r['group'] for r in rows)
    recent_ct = collections.Counter(r['group'] for r in rows if recent(r))
    counts = '\n'.join(f'| {label} | {ct[key]} | {recent_ct[key]} |'
                        for key,label in GROUPS.items())
    src = (ROOT / 'main.tex').read_text(encoding='utf-8')
    titles = dict(re.findall(r'^\\newcommand\{\\(cnTitle|enTitle)\}\{([^{}]+)\}$', src, re.M))
    stats = {'TITLE':titles['cnTitle'], 'ENGLISH':titles['enTitle'],
             'N':len(rows), 'CORE':len(core), 'RECENT':sum(recent_ct.values()),
             'PATENTS':sum(r['kind']=='P' for r in rows),
             'DOI':sum(bool(r['doi']) for r in rows), 'PDF':sum(bool(r['pdf']) for r in rows),
             'TESTED':sum(r.get('pdf_status')=='signature' for r in rows),
             'RESTRICTED':sum(bool(r['pdf']) and r.get('pdf_status')!='signature' for r in rows),
             'NOFILE':sum(not r['pdf'] for r in rows),
             **counts_in_text, 'BIO':ct['human']+ct['insect']+ct['bionic'],
             'E':sum(not re.search(r'[\u4e00-\u9fff]', r['title']) for r in rows),
             'COUNTS':counts,'PRECISION':table(core,True),'ALL':table(numbered)}
    text = (ROOT/'tools/README.in.md').read_text(encoding='utf-8')
    index = {row['key']: str(i) for i, row in numbered}
    text = re.sub(rf'@@ref:({KEY})@@', lambda m: index[m[1]], text)
    def substitute(m):
        return str(stats[m[1]])
    result = re.sub(r'@@([A-Z]+)@@',substitute,text)
    if '@@' in result:
        raise ValueError('模板中存在未替换的字段')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check',action='store_true',help='check for stale outputs without writing')
    parser.add_argument('--aux', type=Path, nargs='+', help='check one or more compiled .aux files')
    args=parser.parse_args()
    data=json.loads((ROOT/'literature.json').read_text(encoding='utf-8'))
    keys, counts_in_text=cited()
    validate(data,keys)
    by_key={r['key']:r for r in data}
    rows=[by_key[k] for k in keys]
    for aux in args.aux or []:
        content = aux.read_text(encoding='utf-8')
        compiled = re.findall(r'\\bibcite\{(\w+)\}\{(\d+)\}', content)
        groups = re.findall(r'\\citation\{([^}]+)\}', content)
        order = list(dict.fromkeys(k.strip() for group in groups for k in group.split(',')))
        if compiled != [(k,str(i)) for i,k in enumerate(keys,1)] or order != keys:
            sys.exit(f'{aux} 的引用顺序、编号或覆盖范围不符，请重新生成书目并编译')
    files={'references.tex':bibliography(rows), 'README.md':readme(rows,counts_in_text)}
    for path, text in files.items():
        check_terminology(path, text)
    for core, section in [(True, 'core'), (False, 'all')]:
        block = files['README.md'].split(f'<a id="{section}"></a>',1)[1].split('<a id=',1)[0]
        ids = set()
        for line in block.splitlines():
            if not re.match(r'^\| \d+ \|', line):
                continue
            fields = re.split(r'(?<!\\)\|', line)[1:-1]
            number = int(fields[0])
            rec = rows[number-1]
            if number in ids or len(fields) != 7 or link(rec['title'],rec['url']) != fields[1].strip():
                raise ValueError(f'{section} 文献表第 {number} 项重复、列数异常或题名不匹配')
            ids.add(number)
        if ids != {n for n,r in enumerate(rows,1) if not core or r['core']}:
            raise ValueError(f'{section} 文献表与书目不符')
    for fn, body in files.items():
        path=ROOT/fn
        if args.check:
            if not path.is_file() or path.read_text(encoding='utf-8')!=body:
                sys.exit(f'{fn} 已过期，请运行 python3 tools/sync.py')
        else:
            path.write_text(body,encoding='utf-8')
    print(f"{len(rows)} 条文献，{counts_in_text['HAN']} 个正文源文件汉字。编号按首次引用顺序。")


if __name__ == '__main__':
    main()
