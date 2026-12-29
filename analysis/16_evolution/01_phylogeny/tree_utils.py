"""Small Newick utilities; preserve topology, validate clades, never force dates."""
import re

SPECIES = ['Larimichthys_crocea', 'Larimichthys_polyactis', 'Collichthys_lucidus', 'Nibea_albiflora', 'Nibea_coibor', 'Bahaba_taipingensis', 'Argyrosomus_regius', 'Argyrosomus_japonicus', 'Miichthys_miiuy', 'Pennahia_pawak', 'Sciaenops_ocellatus', 'Oncorhynchus_mykiss', 'Salmo_salar']
SALMONIDS = {'Oncorhynchus_mykiss', 'Salmo_salar'}

class Node:
    def __init__(self, name='', length=None, children=None):
        self.name, self.length, self.children = name, length, children or []
    def leaves(self):
        return sum((c.leaves() for c in self.children), []) if self.children else [self.name]

def parse_tree(text):
    tokens = re.findall(r"'[^']*'|[(),:;]|[^\s(),:;]+", text.strip())
    pos = 0
    def read():
        nonlocal pos
        kids = []
        if tokens[pos] == '(':
            pos += 1
            kids.append(read())
            while tokens[pos] == ',':
                pos += 1; kids.append(read())
            if tokens[pos] != ')': raise ValueError('Invalid Newick')
            pos += 1
        name = ''; length = None
        if pos < len(tokens) and tokens[pos] not in (',', ')', ':', ';'):
            name = tokens[pos]; pos += 1
        if pos < len(tokens) and tokens[pos] == ':':
            pos += 1; length = float(tokens[pos]); pos += 1
        return Node(name, length, kids)
    root = read()
    if tokens[pos:] != [';']: raise ValueError('Invalid Newick ending')
    return root

def walk(n):
    yield n
    for c in n.children: yield from walk(c)

def topology(n):
    return '(' + ','.join(topology(c) for c in n.children) + ')' if n.children else n.name

def clades(n):
    return {frozenset(x.leaves()) for x in walk(n) if x.children}

def rooted_from_iqtree(text):
    root = parse_tree(text)
    if sorted(root.leaves()) != sorted(SPECIES): raise ValueError('Expected thirteen exact species names')
    graph = {}
    def link(n):
        graph.setdefault(n, [])
        for c in n.children:
            graph.setdefault(c, []).append(n); graph[n].append(c); link(c)
    link(root)
    # Suppress a representational degree-two root before selecting the outgroup edge.
    if len(graph[root]) == 2:
        a, b = graph.pop(root)
        graph[a].remove(root); graph[b].remove(root)
        graph[a].append(b); graph[b].append(a)
    def tips(n, parent):
        if not n.children: return {n.name}
        return set().union(*(tips(c, n) for c in graph[n] if c is not parent))
    edges = [(n, c) for n in graph for c in graph[n] if tips(c, n) == SALMONIDS]
    if len(edges) != 1: raise ValueError('IQ-TREE does not support a single salmonid outgroup edge; inspect topology')
    def orient(n, parent):
        kids = [orient(c, n) for c in graph[n] if c is not parent]
        if kids and len(kids) != 2: raise ValueError('Tree is not fully bifurcating')
        kids.sort(key=lambda c: min(c.leaves()))
        return Node('' if kids else n.name, children=kids)
    a, b = edges[0]
    result = Node(children=[orient(a, b), orient(b, a)])
    return result

def calibrated(n, bounds):
    label = ''
    if frozenset(n.leaves()) in bounds:
        lo, hi = bounds[frozenset(n.leaves())]
        label = "'B(%.12g,%.12g,0.025,0.025)'" % (lo/100, hi/100)
    return (('(' + ','.join(calibrated(c, bounds) for c in n.children) + ')')
            if n.children else n.name) + label

def numbered_output_tree(path, expected):
    # Read PAML's own node labels instead of hard-coding a preorder numbering.
    candidate = None
    with path.open(errors='replace') as handle:
        for line in handle:
            if line.lstrip().startswith('(') and ';' in line and 'Larimichthys_crocea' in line:
                try:
                    n = parse_tree(line.strip())
                    for x in walk(n):
                        if not x.children: x.name = re.sub(r'^\d+_', '', x.name)
                    if sorted(n.leaves()) == sorted(SPECIES) and all(x.name.isdigit() for x in walk(n) if x.children):
                        candidate = n
                except (ValueError, IndexError): pass
    if candidate is None: raise ValueError('PAML numbered species tree not found in ' + str(path))
    if clades(candidate) != clades(expected): raise ValueError('PAML node topology differs from prepared topology')
    return candidate

def dated(n, ages, parent_age=None):
    age = ages['t_n' + n.name] if n.children else 0.
    if n.children:
        s = '(' + ','.join(dated(c, ages, age) for c in n.children) + ')'
    else: s = n.name
    if parent_age is not None:
        length = parent_age - age
        if length <= 0: raise ValueError('Nonpositive branch length; inspect posterior node mapping')
        s += ':' + format(length, '.10g')
    return s
