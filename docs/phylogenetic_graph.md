# PhylogeneticGraph

Справочник по классу `PhylogeneticGraph` для работы с ориентированными филогенетическими деревьями митохондриальной ДНК. Класс объединяет топологический анализ, импорт референсных деревьев, реконструкцию последовательностей и анализ мутационных событий.

Документация описывает предоставленную версию `graph.py` (1143 строки). Она не подтверждает биологическую достоверность исходных деревьев mitoLEAF и YFull.

## Содержание

- [Быстрый старт](#быстрый-старт)
- [Модель данных](#модель-данных)
- [Импорт деревьев](#импорт-деревьев)
- [Справочник методов](#справочник-методов)
- [Реконструкция и анализ мутаций](#реконструкция-и-анализ-мутаций)
- [Валидация](#валидация)
- [Ограничения и известные проблемы](#ограничения-и-известные-проблемы)

## Быстрый старт

### Зависимости

- Python 3.10+ (аннотации объединений типов и `itertools.pairwise`).
- NetworkX.
- Biopython.

Примеры проверены на NetworkX 3.6.1 и Biopython 1.86. Минимальные совместимые версии этих библиотек отдельно не устанавливались.

```bash
python -m pip install networkx biopython
```

Если в репозитории уже существует файл зависимостей, следует использовать его. В примерах предполагается, что `graph.py` доступен как модуль `graph`; для размещения в пакете, например `utils/graph.py`, поменяйте импорт на `from utils.graph import PhylogeneticGraph`.

### Искусственное дерево

Все последующие примеры используют это дерево, если не указано иное. Четырёхбуквенная последовательность `ACGT` — условный референс, а не настоящая rCRS.

```python
import networkx as nx
from Bio.Seq import Seq
from graph import PhylogeneticGraph

G = nx.DiGraph(root="MRCA", root_mutations=["A1G"])
G.add_node("MRCA", HG="A1G", profiles=[], is_superhaplo=False, is_phylo_superhaplo=False, is_leaf=True)
graph = PhylogeneticGraph(G, reference_sequence=Seq("ACGT"))

for node in ("HG1", "HG2", "HG3"):
    graph.add_node(node)

graph.add_edge("MRCA", "HG1", mutations=["G1A", "C2T"])
graph.add_edge("HG1", "HG2", mutations=["T2C", "G3A"])
graph.add_edge("HG1", "HG3", mutations=["T4C"])
graph.add_reference_node("HG1")

assert graph.validate()["valid"]
```

```mermaid
graph TD
    R["MRCA: GCGT"] -->|G1A, C2T| H1["HG1: ATGT"]
    H1 -->|T2C, G3A| H2["HG2: ACAT"]
    H1 -->|T4C| H3["HG3: ATGC"]
    H1 -->|T2C| REF["rCRS: ACGT"]
```

| Узел | Последовательность | Итоговая сигнатура относительно референса |
| --- | --- | --- |
| MRCA | `GCGT` | `['A1G']` |
| HG1 | `ATGT` | `['C2T']` |
| HG2 | `ACAT` | `['G3A']` |
| HG3 | `ATGC` | `['C2T', 'T4C']` |
| rCRS | `ACGT` | `[]` |

## Модель данных

### Топология

В основе класса лежит `nx.DiGraph`: ребро направлено от предка к потомку. При инициализации требуется непустое ориентированное дерево с единственным корнем (`nx.is_arborescence`). Мультиграфы не поддерживаются. Идентификаторы вершин должны быть хешируемыми. Для JSON используются строки, для Newick — целые числа.

rCRS — референсная последовательность, а не корневой предок. При необходимости она добавляется отдельным терминальным узлом под явно выбранным родителем. Мутации этого ребра вычисляются как различия последовательностей, поэтому оно не является независимым подтверждением эволюционных событий.

### Конструктор

```python
PhylogeneticGraph(G, reference="rCRS", reference_sequence=None, root_sequence=None, reference_parent=None,
                  root_signature_is_reference_relative=None, mutations_are_branch_events=None)
```

| Параметр | Тип | Назначение |
| --- | --- | --- |
| `G` | `nx.DiGraph` | Исходное дерево. Используется без копирования. |
| `reference` | `str` | Имя референсного узла, по умолчанию `rCRS`. |
| `reference_sequence` | `Seq \| None` | Референсная последовательность. |
| `root_sequence` | `Seq \| None` | Известная последовательность корня. |
| `reference_parent` | `Hashable \| None` | При указании добавляется референсный лист. |
| `root_signature_is_reference_relative` | `bool \| None` | Подтверждение направления сигнатуры: референс → корень. |
| `mutations_are_branch_events` | `bool \| None` | Подтверждение того, что аннотации рёбер являются событиями предок → потомок. |

Последние два аргумента только именованные. Для вручную созданного дерева `None` означает использование метаданных графа, а при их отсутствии — `True`. Импортёры JSON по умолчанию передают `False` для обоих флагов.

Если имеется референс и подтверждённая корневая сигнатура, конструктор восстанавливает корень. Если одновременно передана последовательность корня, проверяет их совпадение. Когда обе последовательности известны, сигнатура корня пересчитывается как итоговое различие между ними. Последовательности должны быть определёнными, непустыми и иметь одинаковую длину, если предоставлены обе.

### Атрибуты экземпляра

| Атрибут | Содержание |
| --- | --- |
| `G`, `nodes`, `edges` | Граф NetworkX и его представления узлов и рёбер. |
| `root` | Идентификатор корня текущего дерева или поддерева. |
| `reference`, `reference_sequence` | Имя и последовательность референса. |
| `root_sequence` | Последовательность корня либо `None`. |
| `root_signature` | Список корневых мутаций либо `None`; интерпретируется по флагу направления. |
| `root_signature_is_reference_relative` | Флаг семантики корневой сигнатуры. |
| `mutations_are_branch_events` | Флаг семантики аннотаций рёбер. |

`G`, `nodes`, `edges` — изменяемые представления исходного графа. Внешние изменения могут нарушать инварианты класса. Для независимого объекта используйте `copy()`; для изменения мутаций — `set_edge_mutations()`.

### Атрибуты узлов

| Поле | Тип и назначение |
| --- | --- |
| `HG` | `str \| None` — исходная мутационная аннотация; обязательное поле. |
| `profiles` | `list` — профили; обязательное поле. |
| `is_superhaplo`, `is_phylo_superhaplo` | `bool \| None` — признаки супрагаплогрупп; обязательные поля. |
| `name` | Отображаемое имя; может отличаться от идентификатора Newick. |
| `is_leaf` | Признак терминального узла. |
| `is_star` | Признак узла YFull со звёздочкой. |
| `is_reference` | Признак референсного узла. |
| `source_attributes` | Исходные поля JSON, кроме `children`. |
| `confidence`, `comment` | Дополнительные поля Newick. |
| `sequence` | Последовательность явно добавленного референсного узла. |

### Атрибуты рёбер

| Поле | Тип и назначение |
| --- | --- |
| `mutations` | `list[str] \| None` — упорядоченная аннотация; обязательное поле. |
| `verified` | `bool` — установленный пользователем признак проверки; обязательное поле. |
| `mutation_count` | `int \| None` — число аннотированных событий, включая повторы. |
| `branch_length` | Числовая длина ветви либо `None`. |

`mutations=[]` означает известное отсутствие событий, `mutations=None` — неизвестную аннотацию. Отсутствующий ключ также воспринимается методами реконструкции как неизвестная аннотация. `verified=True` не означает, что класс автоматически выполнил биологическую проверку.

### Метаданные графа

`G.graph` может содержать `root`, `reference`, `root_mutations`, `root_signature_is_reference_relative`, `mutations_are_branch_events`, `source`, `reference_source`, `source_root_mutations`, `rooted`, `root_branch_length`, `incoming_edge`. Последнее поле сохраняет исходное входящее ребро при извлечении поддерева. Метаданные `rooted` из Newick не заменяют биологическую процедуру укоренения.

## Импорт деревьев

### mitoLEAF и YFull

```python
mitoleaf = PhylogeneticGraph.from_mitoleaf("data/reference/mitoleaf.json")
yfull = PhylogeneticGraph.from_yfull("data/reference/current_mtree.json", include_star_nodes=False)
```

| Источник | Идентификатор | Поле мутаций | Разделитель |
| --- | --- | --- | --- |
| mitoLEAF | `name` | `HG` | Пробельные символы |
| YFull | `id` | `snps` | Запятая |

Ожидается вложенный JSON-объект с массивами `children`. Отсутствующая аннотация преобразуется в `None`, пустая строка — в `[]`. Дубли идентификаторов и неверные типы полей вызывают исключения. При исключении узлов `*` импортёр запрещает удалять внутренний узел или корень, чтобы не потерять целое поддерево.

Искусственный пример входного mitoLEAF JSON:

```json
{"name": "MRCA", "HG": "A1G", "children": [{"name": "HG1", "HG": "G1A C2T", "children": []}]}
```

Эквивалентный искусственный YFull JSON:

```json
{"id": "MRCA", "snps": "A1G", "children": [{"id": "HG1", "snps": "G1A,C2T", "children": []}]}
```

Эти схемы описывают ожидания импортёра, а не гарантированный формат любой версии внешней базы.

### Импорт с реконструкцией

```python
rcrs = PhylogeneticGraph.load_reference_sequence("data/reference/rCRS.fasta")
```

Только после независимой проверки направления корневой сигнатуры и семантики аннотаций можно явно разрешить реконструкцию:

```python
# Не запускайте на неподтверждённых аннотациях.
graph = PhylogeneticGraph.from_mitoleaf("data/reference/mitoleaf.json", reference_sequence=rcrs,
    root_signature_is_reference_relative=True, mutations_are_branch_events=True)
# Если родитель существует и его размещение биологически обосновано:
# graph.add_reference_node("H2a2a1")
```

При наличии независимой последовательности корня можно передать `root_sequence=mrca`. Это не подтверждает автоматически семантику рёбер. `load_reference_sequence()` ожидает одну запись FASTA и не проверяет идентичность референса или его длину; проверку версии (например, NC_012920.1 для rCRS), длины и контрольной суммы следует проводить отдельно.

### Newick

```python
tree = PhylogeneticGraph.from_newick("results/tree.nwk")
print(tree.get_root())  # 0
```

Импортируются топология, имена, длины ветвей, поддержка и комментарии. Мутации остаются неизвестными, поэтому без дополнительных аннотаций реконструкция потомков недоступна. Числовые идентификаторы назначаются в порядке обхода дерева; имя клады можно получить как `tree.nodes[node_id]["name"]`.

## Справочник методов

В таблицах аргумент `self` опущен. Для методов импорта общие именованные параметры описаны в разделе конструктора; `from_newick` принимает только `reference`, `reference_sequence`, `root_sequence` из них.

### Создание и изменение дерева

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `load_reference_sequence(filepath)` | `Seq` | Загружает единственную запись FASTA в верхнем регистре. |
| `from_mitoleaf(filepath, **параметры)` | `PhylogeneticGraph` | Импорт mitoLEAF. |
| `from_yfull(filepath, include_star_nodes=False, **параметры)` | `PhylogeneticGraph` | Импорт YFull. |
| `from_newick(filepath, **параметры)` | `PhylogeneticGraph` | Импорт Newick. |
| `add_node(node_name, HG=None, profiles=None, is_superhaplo=False, is_phylo_superhaplo=False)` | `None` | Добавляет изолированную вершину. |
| `add_edge(start, end, mutations=None, verified=False, branch_length=None)` | `None` | Соединяет существующие узлы; запрещает цикл, второго родителя и изменение корня. |
| `add_reference_node(parent)` | `None` | Добавляет референсный лист с вычисленной сигнатурой ребра. |
| `set_edge_mutations(u, v, mutations, verified=False)` | `None` | Заменяет аннотацию, пересчитывает `mutation_count`. |
| `remove_node(node_name)` | `None` | Удаляет узел со всеми потомками; корень удалять нельзя. |
| `copy()` | `PhylogeneticGraph` | Создаёт независимую глубокую копию графа. |
| `get_subtree(node)` | `PhylogeneticGraph` | Создаёт независимое поддерево и по возможности реконструирует новый корень. |

`add_node()` временно нарушает связность до присоединения ребром. `set_edge_mutations()` не валидирует всю ветвь и потомков автоматически. `get_subtree()` может вызвать исключение при неизвестных или неподтверждённых аннотациях, если исходная последовательность корня доступна.

### Навигация, пути и обходы

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `get_root()` | `Hashable` | Корень текущего дерева. |
| `get_parent(node)` | `Hashable \| None` | Непосредственный предок; у корня — `None`. |
| `get_children(node)` | `list[Hashable]` | Непосредственные потомки. |
| `get_ancestors(node)` | `set[Hashable]` | Все строгие предки. |
| `get_descendants(node)` | `set[Hashable]` | Все строгие потомки. |
| `get_leaves()` | `list[Hashable]` | Все вершины без потомков. |
| `get_internal_nodes()` | `list[Hashable]` | Вершины с потомками. |
| `get_siblings(node)` | `list[Hashable]` | Другие дети того же родителя. |
| `is_ancestor(u, v)` | `bool` | Является ли `u` строгим предком `v`. |
| `get_path(source, target)` | `list[Hashable]` | Направленный путь, включая оба конца. |
| `get_root_path(node)` | `list[Hashable]` | Путь от корня. |
| `get_depth(node)` | `int` | Число рёбер от корня. |
| `get_height(node)` | `int` | Максимальное число рёбер до потомка-листа. |
| `get_mrca(nodes)` | `Hashable` | Ближайший общий предок непустого набора. |
| `dfs(source=None)` | `Iterator[Hashable]` | Обход в глубину. |
| `bfs(source=None)` | `Iterator[Hashable]` | Обход в ширину. |
| `topological_sort()` | `Iterator[Hashable]` | Предки предшествуют потомкам. |

```python
assert graph.get_path("MRCA", "HG2") == ["MRCA", "HG1", "HG2"]
assert graph.get_mrca(["HG2", "HG3"]) == "HG1"
assert graph.get_depth("HG2") == 2
assert list(graph.bfs()) == ["MRCA", "HG1", "HG2", "HG3", "rCRS"]
```

Если узла нет, обычно возникает `nx.NodeNotFound`; если направленного пути нет — `nx.NetworkXNoPath`. Для сестринских узлов используйте MRCA или методы расстояний, а не `get_path()`.

### Расстояния

| Метод | Возвращает | Смысл |
| --- | --- | --- |
| `get_distance(u, v, weight=None)` | `int \| float` | Число рёбер или сумма числовых неотрицательных весов через MRCA. |
| `get_mutation_distance(u, v)` | `int` | Число аннотированных событий на обеих ветвях от MRCA. |
| `get_sequence_distance(u, v)` | `int` | Число различающихся позиций итоговых последовательностей. |

`weight="mutation_count"` делегирует подсчёт `get_mutation_distance()`. Для `weight="branch_length"` все веса пути должны быть известны, конечны и неотрицательны. Мутационное расстояние может отличаться от расстояния последовательностей из-за повторных и обратных замен.

```python
assert graph.get_distance("rCRS", "HG2") == 2
assert graph.get_mutation_distance("rCRS", "HG2") == 3
assert graph.get_sequence_distance("rCRS", "HG2") == 1
```

## Реконструкция и анализ мутаций

### Формат событий

Поддерживаются полные записи `A73G` и сокращённые `73G`, в которых не указан исходный нуклеотид. Координаты начинаются с 1. Пробелы по краям и регистр нормализуются парсером. Символы A/C/G/T поддерживаются в изменяемых позициях. Порядок событий берётся из исходной аннотации; порядок между рёбрами соответствует пути.

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `parse_mutation(mutation)` | `tuple[int, str \| None, str]` | Позиция, исходное состояние, конечное состояние. |
| `get_sequence_mutations(source, target)` | `list[str]` | Полные записи итоговых отличий равнодлинных последовательностей. |
| `apply_mutations(sequence, mutations, strict=True)` | `Seq` | Последовательно применяет события; `strict` сверяет явно указанный исходный нуклеотид. |
| `reconstruct_root_sequence()` | `Seq` | Восстанавливает корень из референса и подтверждённой корневой сигнатуры. |
| `reconstruct_sequence(node)` | `Seq` | Восстанавливает последовательность узла из корня и истории событий. |
| `get_ancestral_state(node, position)` | `str` | Состояние заданной позиции; применим и к листьям. |

```python
assert graph.parse_mutation("A73G") == (73, "A", "G")
assert graph.parse_mutation("73G") == (73, None, "G")
assert graph.apply_mutations(Seq("ACGT"), ["A1G", "G1A"]) == Seq("ACGT")
assert graph.reconstruct_root_sequence() == Seq("GCGT")
assert graph.reconstruct_sequence("HG2") == Seq("ACAT")
assert graph.get_ancestral_state("HG2", 3) == "A"
```

### История событий и сигнатуры

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `get_edge_mutations(u, v)` | `list[str]` | Копия аннотации одного ребра; неизвестная аннотация вызывает исключение. |
| `get_path_mutations(source, target)` | `list[str]` | Сырые события вдоль направленного пути без удаления повторов. |
| `get_node_mutation_history(node)` | `list[str]` | События от корня после подтверждения семантики. |
| `get_node_signature(node)` | `list[str]` | Итоговые отличия последовательности узла от референса. |
| `get_reference_mutation_history(node)` | `list[str]` | Конкатенация корневой сигнатуры и истории от корня. |
| `get_reference_path_mutations(node)` | `list[str]` | Направленные полные события на топологическом пути от референсного узла через ближайшего общего предка. |

```python
assert graph.get_edge_mutations("HG1", "HG2") == ["T2C", "G3A"]
assert graph.get_path_mutations("MRCA", "HG2") == ["G1A", "C2T", "T2C", "G3A"]
assert graph.get_node_mutation_history("HG2") == ["G1A", "C2T", "T2C", "G3A"]
assert graph.get_node_signature("HG2") == ["G3A"]
assert graph.get_reference_mutation_history("HG2") == ["A1G", "G1A", "C2T", "T2C", "G3A"]
assert graph.get_reference_path_mutations("HG2") == ["C2T", "T2C", "G3A"]
```

`get_reference_mutation_history()` не проверяет флаг `root_signature_is_reference_relative` самостоятельно: перед вызовом необходимо убедиться, что он установлен и сигнатура корректна. Это преобразование через корень, а не обязательно реальный путь между вершинами.

`get_reference_path_mutations()` требует наличия референсного узла, последовательности референса и возможности реконструировать общего предка. События на восходящем участке инвертируются в обратном порядке; сокращённые записи восстанавливаются до полных. Метод сверяет реконструированный референс с предоставленным FASTA (кроме тривиального вызова для самого референса, который возвращает `[]`).

```python
for node in graph.G:
    events = graph.get_reference_path_mutations(node)
    assert graph.apply_mutations(graph.reference_sequence, events) == graph.reconstruct_sequence(node)
    assert len(events) == graph.get_mutation_distance(graph.reference, node)
```

### Поиск мутаций

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `find_mutation(mutation)` | `list[tuple[u, v, dict]]` | Поиск точных совпадений строки, глубокие копии атрибутов рёбер. |
| `find_mutation_position(position)` | `list` | Предназначен для поиска рёбер с любым событием в позиции; текущая реализация содержит ошибку, см. ограничения. |
| `find_recurrent_mutations()` | `dict[str, list[tuple[u, v]]]` | Строковые обозначения, встречающиеся минимум дважды. |
| `find_back_mutations(strict=True, include_reference=False)` | `list[dict[str, object]]` | Возвраты к предковому состоянию на одном пути. |
| `get_mutation_frequency(...)` | `dict[str \| int, int \| float]` | Абсолютные и относительные частоты событий или рёбер. |

`find_mutation()` и `find_recurrent_mutations()` не нормализуют `73G` до полной замены и не проверяют семантику рёбер. Они пропускают неизвестные аннотации и включают референсное ребро. `find_recurrent_mutations()` учитывает повторения даже на одном ребре и не доказывает независимость событий.

```python
print([(u, v) for u, v, _ in graph.find_mutation("T2C")])
# [('HG1', 'HG2'), ('HG1', 'rCRS')]
print(graph.find_recurrent_mutations())
# {'T2C': [('HG1', 'HG2'), ('HG1', 'rCRS')]}
```

### Обратные мутации

`find_back_mutations()` использует DFS с восстановлением истории при выходе из ветви. `strict=True` ищет инверсию последней замены в той же позиции, `strict=False` — возврат к любому более раннему состоянию; в расширенном режиме выбирается последнее событие, покинувшее восстанавливаемое состояние. Неизвестные аннотации и несогласованные события вызывают исключение. Сокращённые записи нормализуются по текущему состоянию.

```python
print(graph.find_back_mutations())
```

```python
[{'position': 2, 'forward_mutation': 'C2T', 'back_mutation': 'T2C',
  'forward_edge': ('MRCA', 'HG1'), 'back_edge': ('HG1', 'HG2'),
  'restored_state': 'C', 'forward_event_index': 2, 'back_event_index': 1,
  'distance': 0, 'intermediate_mutations': []}]
```

`forward_event_index` и `back_event_index` — номера событий на соответствующих рёбрах с единицы. `distance` — число рёбер между событиями (0 для смежных или одного ребра). `intermediate_mutations` содержит промежуточные события только в этой позиции. Искусственное референсное ребро по умолчанию исключается.

### Частоты

```python
get_mutation_frequency(mode="substitution", normalization=None, *, include_reference=False,
                       verified_only=False, sort=True, min_count=1)
```

| `mode` | Ключ |
| --- | --- |
| `substitution` | Полная замена, например `C2T`. |
| `position` | Целочисленная позиция, например `2`. |
| `derived_state` | Позиция и конечное состояние, например `2T`. |
| `mutation_type` | Тип замены без позиции, например `C>T`. |

| `normalization` | Смысл |
| --- | --- |
| `None` | Число событий. |
| `events` | Число событий / все включённые события. |
| `edges` | Число включённых аннотированных рёбер с ключом / все включённые аннотированные рёбра. |

При `edges` каждый ключ учитывается на ребре один раз. Неизвестные аннотации исключаются; пустые аннотации входят в знаменатель по рёбрам. `min_count` фильтрует результат после вычисления знаменателя. `verified_only=True` исключает рёбра без признака проверки. `sort=True` сортирует по убыванию частоты.

```python
print(graph.get_mutation_frequency(mode="position"))
# {2: 2, 1: 1, 3: 1, 4: 1}
print(graph.get_mutation_frequency(mode="position", normalization="events"))
# {2: 0.4, 1: 0.2, 3: 0.2, 4: 0.2}
print(graph.get_mutation_frequency(mode="position", normalization="edges"))
# {2: 0.6666666666666666, 1: 0.3333333333333333, 3: 0.3333333333333333, 4: 0.3333333333333333}
```

Сумма частот по рёбрам может превышать единицу. Эти величины описывают наблюдаемые события на конкретном дереве, а не скорость мутаций на единицу времени: для оценки мутабельности необходима эволюционная экспозиция и учёт смещений выборки.

## Валидация

| Метод | Возвращает | Назначение |
| --- | --- | --- |
| `is_dag()` | `bool` | Нет ориентированных циклов. |
| `is_connected()` | `bool` | Слабая связность. |
| `is_arborescence()` | `bool` | Свойство ориентированного дерева. |
| `find_roots()` | `list[Hashable]` | Все вершины без родителей. |
| `find_cycles(limit=100)` | `list[list[Hashable]]` | До `limit` простых циклов. |
| `find_multiple_parents()` | `dict[Hashable, list[Hashable]]` | Узлы с несколькими предками-родителями. |
| `find_unreachable_nodes(root=None)` | `set[Hashable]` | Узлы, недостижимые из указанного корня. |
| `validate_path(path)` | `bool` | Непустой направленный путь без повторов вершин. |
| `validate_attributes()` | `dict[str, Any]` | Отчёт о наличии и типах обязательных полей, согласованности отдельных производных атрибутов. |
| `validate(check_attributes=True)` | `dict[str, Any]` | Комплексная структурная проверка. |
| `validate_mutation_path(source, target, expected_sequence=None)` | `dict[str, Any]` | Проверка событий на направленном пути с остановкой на первой ошибке. |

Структурный отчёт `validate()` содержит `n_nodes`, `n_edges`, `is_dag`, `is_connected`, `is_arborescence`, `roots`, `multiple_parents`, `cycles`, `unreachable_nodes`, `root_consistent`, `attributes`, `errors`, `valid`. Вложенный отчёт атрибутов содержит словари `missing_node_attributes`, `missing_edge_attributes`, `invalid_node_attributes`, `invalid_edge_attributes` и признак `valid`.

```python
report = graph.validate_mutation_path("MRCA", "HG2", expected_sequence=Seq("ACAT"))
print(report)
```

```python
{'valid': True, 'path': ['MRCA', 'HG1', 'HG2'], 'checked_mutations': 4,
 'error': None, 'edge': None, 'mutation': None, 'event_index': None, 'sequence': Seq('ACAT')}
```

| Поле отчёта пути | Значение |
| --- | --- |
| `valid` | Результат проверки. |
| `path` | Найденный направленный путь. |
| `checked_mutations` | Число успешно применённых событий на запрошенном участке. |
| `error` | Описание первой ошибки или `None`. |
| `edge`, `mutation`, `event_index` | Ребро, событие и его номер с единицы, если ошибка локализована. |
| `sequence` | Реконструированный `Seq`, если путь обработан полностью (в том числе при несовпадении ожидаемой последовательности). |

```python
broken = graph.copy()
broken.set_edge_mutations("HG1", "HG2", ["G1T"])
report = broken.validate_mutation_path("MRCA", "HG2")
assert not report["valid"]
assert report["edge"] == ("HG1", "HG2")
assert report["mutation"] == "G1T"
# error: Expected G, found A at position 1
```

`validate_mutation_path()` реконструирует исходный узел существующим методом, затем строго проверяет события на запрошенном участке. Ошибка до начала этого участка не всегда имеет локализацию в полях `edge` и `mutation`. Сравнение с независимо полученной последовательностью усиливает проверку, но не доказывает уникальность или биологическую правильность пути. `validate()` не запускает эту проверку для всего дерева.

### Внутренние методы

| Метод | Назначение |
| --- | --- |
| `_normalize_sequence(sequence)` | Проверка типа `Seq`, определённости, длины и алфавита IUPAC; верхний регистр. |
| `_copy_mutations(mutations)` | Проверка списка непустых строк и копирование с сохранением `None`. |
| `_from_reference_json(...)` | Общий импортёр вложенного JSON для mitoLEAF и YFull. |
| `_require_node(node)` | Проверка наличия узла; `nx.NodeNotFound` при отсутствии. |

Внутренние методы не являются стабильным публичным интерфейсом.

## Ограничения и известные проблемы

1. **Ошибка `find_mutation_position()`.** В текущей версии используется `result_edges.edges.append(...)`, что приводит к `AttributeError` при первом совпадении. Кроме того, `None` не является итерируемой аннотацией. Если нужен список уникальных рёбер, рекомендуемое исправление (не внесено в исходник):

   ```python
   def find_mutation_position(self, position: int) -> list[tuple[Hashable, Hashable, dict[str, Any]]]:
       """Возвращает копии рёбер с хотя бы одной мутацией в указанной позиции."""
       if not isinstance(position, int) or isinstance(position, bool) or position < 1:
           raise ValueError("Invalid position")
       return [(u, v, deepcopy(data)) for u, v, data in self.edges(data=True)
               if any(self.parse_mutation(m)[0] == position for m in (data.get("mutations") or []))]
   ```

   Исправление пропускает неизвестные аннотации, включает референсное ребро и прекращает поиск на ребре после первого совпадения. Неподдерживаемые форматы могут вызвать исключение.

2. **Нормализация источников.** Поля `HG` и `snps` необходимо проверить на соответствие ветвевым событиям, координатам и направлению корневой сигнатуры. Сам импорт сохраняет исходные аннотации и не выполняет такой проверки.
3. **Инделы и неоднозначность.** Не поддерживаются вставки, делеции, специальные обозначения обратных замен и неоднозначные изменяемые позиции. Неизменившиеся IUPAC-символы могут сохраняться в последовательности. `apply_mutations()` не запрещает тождественные замены и может применить сокращённую запись к неоднозначной позиции; `validate_mutation_path()` проверяет это строже.
4. **Частоты не заменяют проверку пути.** В режимах полных замен явно указанный исходный нуклеотид первого события позиции на ребре принимается из аннотации; состояние родителя при этом не перепроверяется. В режимах `position` и `derived_state` анализируются разобранные записи без проверки состояний и координат относительно длины генома.
5. **Референсное ребро.** Поиск точных и повторяющихся записей включает вычисленное ребро rCRS. Частоты и обратные мутации исключают его по умолчанию. При научном анализе необходимо явно определить единый набор рёбер.
6. **Изменяемые атрибуты.** Прямое изменение `G`, `nodes`, `edges` может рассогласовать метаданные, корневую сигнатуру или сохранённую последовательность референса. После редактирования рёбер проверяйте затронутые пути и при необходимости соответствие референса FASTA.
7. **Масштабирование.** Кэширование состояний не реализовано. Повторная реконструкция узлов и нормализация сокращённых мутаций могут многократно обходить одни и те же пути. Эффективность на сотнях тысяч образцов не измерялась.
8. **Валидация реальных данных.** Примеры документации проверены на искусственном дереве. Реальные файлы YFull, mitoLEAF и rCRS не предоставлены для этой проверки. Полное тестовое покрытие не заявляется.

### Рекомендуемый порядок анализа

1. Импортировать топологию без подтверждения семантики мутаций.
2. Выполнить `validate()`; отдельно изучить исходные аннотации и систему координат.
3. После подтверждения семантики повторно импортировать дерево с последовательностями и нужными флагами.
4. Проверить пути к контрольным узлам с независимыми последовательностями.
5. При необходимости присоединить референсный лист и проверить совпадение его реконструкции с FASTA.
6. Вычислять сигнатуры, частоты, гомоплазии и расстояния с явно заданной политикой учёта референсного ребра.

В публикациях и отчётах сохраняйте версию исходного дерева, версию референса, параметры импорта, политику фильтрации и подтверждение семантики аннотаций.
