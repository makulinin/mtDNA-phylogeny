# PhylogeneticGraph — техническое руководство

Снимок документации от 19 декабря 2026 года. Полный справочник сигнатур доступен в составе сайта документации.

---

## Быстрый старт

#### Зависимости

- Python 3.11+ (рекомендуемая среда)
- NetworkX
- Biopython
- pandas ≥ 2.1 (экспорт таблиц)

Контрольная среда: Python 3.13.5, NetworkX 3.6.1, Biopython 1.86, pandas 2.2.3.

```bash
python -m pip install networkx biopython "pandas>=2.1"
```

#### Искусственное дерево

Все последующие примеры используют это дерево, если не указано иное.
```python
import networkx as nx
from Bio.Seq import Seq
from utils.graph import PhylogeneticGraph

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

### Рабочий сценарий

После построения искусственного дерева из примера:

```python
graph.register_samples(["s1", "s2", "s3"])
graph.assign_sample("s1", "HG2")
graph.assign_sample("s2", "HG3")
assert graph.validate_assignments()["valid"]
assert graph.calculate_carrier_counts()["MRCA"]["total_count"] == 2
assert graph.get_unplaced_samples() == {"s3"}
assert graph.get_statistics()["samples"]["n_placed"] == 2
```

Для сохранения результатов (локальная директория, исключённая из Git):

```python
graph.to_json("results/graph/tree.json")
graph.to_newick("results/graph/tree.nwk")
graph.to_graphml("results/graph/tree.graphml")
graph.to_tsv("results/graph/tables")
```

> **Реальные данные**
> Перед реконструкцией из внешнего JSON проверьте направление и формат аннотаций. Пример использует искусственную последовательность из четырёх оснований, а не настоящий rCRS.


---

## Модель данных

#### Топология

В основе класса лежит `nx.DiGraph`: ребро направлено от предка к потомку. При инициализации создается непустое ориентированное дерево с единственным корнем (`nx.is_arborescence`). Мультиграфы не поддерживаются. Идентификаторы вершин должны быть хешируемыми.

rCRS — референсная последовательность. При необходимости она добавляется отдельным терминальным узлом под явно выбранным родителем.

#### Конструктор

```python
PhylogeneticGraph(G, reference="rCRS", reference_sequence=None, root_sequence=None, reference_parent=None,
                  root_signature_is_reference_relative=None, mutations_are_branch_events=None)
```

| Параметр | Тип | Назначение |
| --- | --- | --- |
| `G` | `nx.DiGraph` | Исходное дерево.|
| `reference` | `str` | Имя референсного узла, по умолчанию `rCRS`. |
| `reference_sequence` | `Seq \| None` | Референсная последовательность. |
| `root_sequence` | `Seq \| None` | Известная последовательность корня. |
| `reference_parent` | `Hashable \| None` | При указании добавляется референсный лист. |
| `root_signature_is_reference_relative` | `bool \| None` | Подтверждение направления сигнатуры: референс → корень. |
| `mutations_are_branch_events` | `bool \| None` | Подтверждение того, что аннотации рёбер являются событиями предок → потомок. |

Если имеется референс и подтвержденная корневая сигнатура, конструктор восстанавливает корень. Если одновременно передана последовательность корня, проверяет их совпадение. Когда обе последовательности известны, сигнатура корня пересчитывается как итоговое различие между ними. Последовательности должны быть определенными, непустыми и иметь одинаковую длину, если предоставлены обе.

#### Атрибуты экземпляра

| Атрибут | Содержание |
| --- | --- |
| `G`, `nodes`, `edges` | Граф NetworkX и его представления узлов и рёбер. |
| `root` | Идентификатор корня текущего дерева или поддерева. |
| `reference`, `reference_sequence` | Имя и последовательность референса. |
| `root_sequence` | Последовательность корня либо `None`. |
| `root_signature` | Список корневых мутаций либо `None`; интерпретируется по флагу направления. |
| `root_signature_is_reference_relative` | Флаг семантики корневой сигнатуры. |
| `mutations_are_branch_events` | Флаг семантики аннотаций рёбер. |

Дополнительные атрибуты экземпляра: `sample_to_node: dict[str, Hashable]` — индекс назначений; `registered_samples: set[str]` — реестр всей выборки.

`G`, `nodes`, `edges` — изменяемые представления исходного графа. Внешние изменения могут нарушать инварианты класса. Для независимого объекта используйте `copy()`; для изменения мутаций — `set_edge_mutations()`.

#### Атрибуты узлов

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
| `assigned_samples` | `set[str]` — непосредственно назначенные образцы; отсутствие поля означает пустое множество. |
| `direct_count`, `total_count` | Вычисляемые числа носителей; могут устареть после изменения назначений. |

#### Атрибуты рёбер

| Поле | Тип и назначение |
| --- | --- |
| `mutations` | `list[str] \| None` — упорядоченная аннотация; обязательное поле. |
| `verified` | `bool` — установленный пользователем признак проверки; обязательное поле. |
| `mutation_count` | `int \| None` — число аннотированных событий, включая повторы. |
| `branch_length` | Числовая длина ветви либо `None`. |

`mutations=[]` означает известное отсутствие событий, `mutations=None` — неизвестную аннотацию. Отсутствующий ключ также воспринимается методами реконструкции как неизвестная аннотация. `verified=True` не означает, что класс автоматически выполнил биологическую проверку.

#### Метаданные графа

`G.graph` может содержать `root`, `reference`, `root_mutations`, `root_signature_is_reference_relative`, `mutations_are_branch_events`, `source`, `reference_source`, `source_root_mutations`, `rooted`, `root_branch_length`, `incoming_edge`, `registered_samples`. Поле `incoming_edge` сохраняет исходное входящее ребро при извлечении поддерева. Метаданные `rooted` из Newick не заменяют биологическую процедуру укоренения.

### Инварианты

- В связном ориентированном дереве каждый некорневой узел имеет ровно одного родителя; число рёбер равно числу узлов минус один.
- rCRS не является предковой последовательностью.
- Назначение образца уникально; его индекс согласован с атрибутом узла.
- Прямое редактирование NetworkX обходит проверки и может нарушить эти инварианты.

---

## Импорт деревьев

#### mitoLEAF и YFull

```python
mitoleaf = PhylogeneticGraph.from_mitoleaf("data/reference/mitoleaf.json")
yfull = PhylogeneticGraph.from_yfull("data/reference/current_mtree.json", include_star_nodes=False)
```

| Источник | Идентификатор | Поле мутаций | Разделитель |
| --- | --- | --- | --- |
| mitoLEAF | `name` | `HG` | Пробельные символы |
| YFull | `id` | `snps` | Запятая |

Ожидается вложенный JSON-объект с массивами `children`. Отсутствующая аннотация преобразуется в `None`, пустая строка — в `[]`. Дубли идентификаторов и неверные типы полей вызывают исключения. При исключении узлов `*` импортер запрещает удалять внутренний узел или корень, чтобы не потерять целое поддерево.

Пример входного mitoLEAF JSON:

```json
{"name": "MRCA", "HG": "A1G", "children": [{"name": "HG1", "HG": "G1A C2T", "children": []}]}
```

Эквивалентный YFull JSON:

```json
{"id": "MRCA", "snps": "A1G", "children": [{"id": "HG1", "snps": "G1A,C2T", "children": []}]}
```

#### Импорт с реконструкцией

```python
rcrs = PhylogeneticGraph.load_reference_sequence("data/reference/rCRS.fasta")
```

Только после независимой проверки направления корневой сигнатуры и семантики аннотаций можно явно разрешить реконструкцию:

```python
graph = PhylogeneticGraph.from_mitoleaf("data/reference/mitoleaf.json", reference_sequence=rcrs,
    root_signature_is_reference_relative=True, mutations_are_branch_events=True)
# Если родитель существует и его размещение биологически обосновано:
# graph.add_reference_node("H2a2a1")
```

При наличии независимой последовательности корня можно передать `root_sequence=mrca`. Это не подтверждает автоматически семантику рёбер. `load_reference_sequence()` ожидает одну запись FASTA и не проверяет идентичность референса или его длину; проверку версии (например, NC_012920.1 для rCRS), длины и контрольной суммы следует проводить отдельно.

#### Newick

```python
tree = PhylogeneticGraph.from_newick("results/tree.nwk")
print(tree.get_root())  # 0
```

Импортируются топология, имена, длины ветвей, поддержка и комментарии. Мутации остаются неизвестными, поэтому без дополнительных аннотаций реконструкция потомков недоступна. Числовые идентификаторы назначаются в порядке обхода дерева; имя клады можно получить как `tree.nodes[node_id]["name"]`.

> **Независимые референсы**
> Импортируйте mitoLEAF и YFull раздельно. Их топологии, номенклатура и мутационные мотивы не объединяются автоматически. Для сравнения требуется явное сопоставление узлов.


---

## Топология и базовые операции

В таблицах аргумент `self` опущен. Полные сигнатуры приведены в справочнике API.

#### Создание и изменение дерева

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

#### Навигация, пути и обходы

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

#### Расстояния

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

---

## Реконструкция и анализ мутаций

#### Формат событий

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

#### История событий и сигнатуры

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

#### Поиск мутаций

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

#### Обратные мутации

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

#### Частоты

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

> **Биологическая интерпретация**
> Повторяющаяся строка мутации не доказывает независимого эволюционного возникновения. Частоты событий и возвращения к состояниям зависят от выбранного корня, версии дерева и полноты аннотаций.


---

## Размещение образцов

Модуль `graph_samples.py` хранит результаты назначения образцов узлам, но не вычисляет само филогенетическое размещение. Один образец может иметь только одно текущее назначение. `profiles` источника не являются назначениями исследуемой выборки.

### Регистрация и назначения

| Метод | Результат | Семантика |
| --- | --- | --- |
| `register_samples(sample_ids)` | `None` | Добавляет идентификаторы в реестр без размещения. |
| `assign_sample(sample_id, node)` | `None` | Назначает узлу, при повторном назначении перемещает; регистрирует образец. |
| `remove_sample(sample_id)` | `bool` | Снимает назначение, оставляя образец зарегистрированным; `False`, если назначения нет. |
| `get_sample_node(sample_id)` | ID или `None` | Поиск текущего узла. |
| `get_node_samples(node)` | `set[str]` | Независимая копия прямых назначений. |
| `get_subtree_samples(node)` | `set[str]` | Объединение назначений узла и потомков. |
| `get_unplaced_samples()` | `set[str]` | Зарегистрированные образцы без назначения. |

```python
graph.register_samples(["s1", "s2", "s3"])
graph.assign_sample("s1", "HG1")
graph.assign_sample("s2", "HG2")
assert graph.get_node_samples("HG1") == {"s1"}
assert graph.get_subtree_samples("HG1") == {"s1", "s2"}
assert graph.get_unplaced_samples() == {"s3"}
```

### Число носителей

Прямое число — число образцов, назначенных конкретному узлу. Суммарное — прямое число плюс назначения всех потомков. Суммарный подсчёт корректен при уникальности назначений.

`N_total(v) = N_direct(v) + Σ N_total(u)`, где суммирование выполняется по непосредственным потомкам `u`.

| Метод | Результат | Сложность |
| --- | --- | --- |
| `get_direct_count(node)` | `int` | O(1) |
| `get_total_count(node)` | `int` | O(размер поддерева) |
| `calculate_carrier_counts()` | Словарь узлов и пар счётчиков | O(V + E) |

```python
assert graph.get_direct_count("HG1") == 1
assert graph.get_total_count("HG1") == 2
counts = graph.calculate_carrier_counts()
assert counts["HG1"] == {"direct_count": 1, "total_count": 2}
```

`calculate_carrier_counts()` обходит узлы в обратном топологическом порядке и записывает `direct_count` и `total_count` в атрибуты узлов. Повторно вызовите его перед экспортом после изменений. `get_direct_count()` и `get_total_count()` вычисляют актуальные значения, не используют сохранённые счётчики.

### Проверка назначений

`validate_assignments()` возвращает `valid`, `duplicates`, `missing_nodes`, `missing_assignments`, `orphan_assignments`, `inconsistent_assignments`, `unregistered_samples`, `invalid_attributes`, `n_registered`, `n_placed`, `n_unplaced`. Наличие неразмещённых образцов допустимо. Метод не исправляет данные и не проверяет достоверность генотипа или гаплогруппы.

> **Согласованность**
> Используйте непустые строковые идентификаторы образцов. Не редактируйте `assigned_samples`, `sample_to_node` и `registered_samples` независимо. Регистрация и назначение не выполняют полной проверки формата идентификатора на входе. Копии поддеревьев наследуют реестр исходной выборки; образцы вне поддерева становятся неразмещёнными относительно этой копии.


---

## Преобразования графа

Модуль `graph_transformations.py` реализует операции над топологией. Для сохранения исходного референса выполняйте деструктивные операции на `graph.copy()`.

| Метод | Изменяет исходный граф | Поведение |
| --- | --- | --- |
| `prune_leaves(nodes)` | Да | Удаляет заданные листья, кроме корня; назначения снимаются. |
| `prune_to_samples(samples)` | Да | Сохраняет пути от исходного корня к размещениям выбранных образцов и только выбранные назначения. |
| `remove_placeholders(reassign_samples=False)` | Да | Удаляет терминальные служебные узлы; занятые сохраняет, если перенос не разрешён. |
| `collapse_unary_nodes()` | Да | Сжимает незанятые некорневые узлы с одним потомком. |
| `collapse_clade(node, reassign_samples=False)` | Да | Удаляет потомков; при разрешении переносит назначения к корню клады. |
| `extract_induced_tree(nodes, keep_root=False)` | Нет | Копия минимального дерева, соединяющего выбранные узлы. |
| `reroot(node)` | Да | Переукореняет и инвертирует события на обратных рёбрах. |
| `relabel_nodes(mapping)` | Да | Одновременное переименование без коллизий. |
| `to_undirected()` | Нет | Независимый `nx.Graph` с `mutation_direction` на рёбрах. |

### Прореживание и выбор поддерева

```python
subset = graph.copy()
subset.prune_to_samples(["s1"])
assert subset.validate()["valid"]
assert subset.validate_assignments()["valid"]
induced = graph.extract_induced_tree(["HG2", "HG3"])
assert induced.root == "HG1"
```

`prune_to_samples()` требует уже размещённые образцы; пустой набор оставляет только корень. Реестр сохраняется. `prune_leaves()` и `prune_to_samples()` могут удалить референсный лист; последовательность референса как атрибут объекта остаётся. `get_subtree()` сохраняет всех потомков, а `extract_induced_tree()` — лишь необходимые пути. В последнем по умолчанию корень — MRCA выбранных узлов; `keep_root=True` сохраняет старый корень. Назначения всех сохранённых узлов остаются в извлечённом дереве.

### Сжатие

```mermaid
flowchart LR
  A[A] -->|A73G| B[B]
  B -->|G73A| C[C]
  X[A] -->|A73G, G73A| Y[C]
```

При сжатии цепочки списки событий конкатенируются, а не объединяются во множество. Если одна аннотация известна, а другая нет, узел не сжимается; если обе неизвестны, новое ребро также получает `None`. Корень, референс, его непосредственный предок и узлы с назначениями сохраняются. Длины суммируются при наличии двух корректных значений; `verified` сбрасывается. Возвращаемое отображение удалённого узла на потомка не является архивом его атрибутов. Произвольные поля удалённых узлов и объединённых рёбер не переносятся.

`collapse_clade()` запрещает удаление референса внутри клады и требует явного `reassign_samples=True`, если потомки содержат образцы. Перенос снижает детализацию классификации. Служебные листья YFull не следует автоматически считать отдельными подтверждёнными кладами; `remove_placeholders()` использует `is_star` или имя `*` для источника YFull.

### Переукоренение

Требуются известная корневая последовательность, подтверждённое направление событий и полная согласованная аннотация пути. Новый корень не может быть референсным листом. Порядок событий на инвертируемых рёбрах обращается, исходный и конечный нуклеотиды меняются местами. Корневая сигнатура пересчитывается при наличии референса, `rooted=False` отражает отсутствие биологического подтверждения новой укоренённости.

```python
rerooted = graph.copy()
before = {n: rerooted.reconstruct_sequence(n) for n in rerooted.nodes}
rerooted.reroot("HG1")
assert before == {n: rerooted.reconstruct_sequence(n) for n in rerooted.nodes}
```

> **Методологическая оговорка**
> Техническое переукоренение сохраняет состояния при согласованных событиях, но меняет их эволюционную интерпретацию. Оно не подтверждает истинность нового MRCA.

### Переименование и неориентированное представление

`relabel_nodes()` обновляет корень, имя референса и индекс назначений; произвольные атрибуты со ссылками на идентификаторы не обновляются автоматически. `to_undirected()` сохраняет исходное направление мутаций в `mutation_direction`; это представление для топологических алгоритмов, а не самостоятельный объект реконструкции.

После изменений проверяйте `validate()`, `validate_assignments()` и пересчитывайте счётчики носителей.

---

## Статистика графа

Модуль `graph_statistics.py` возвращает описательную статистику без изменения графа. Распределения имеют формат `значение → количество узлов или рёбер`. Сортировка по значениям выполняется внутри методов.

| Метод | Единица наблюдения | Параметры и интерпретация |
| --- | --- | --- |
| `get_degree_distribution(mode="out")` | Узел | `in`, `out`, `total` — входящая, исходящая, полная степень. |
| `get_depth_distribution()` | Узел | Число рёбер от корня; глубина корня 0. |
| `get_branch_length_distribution(include_reference=False)` | Ребро | Точные известные длины; без биннинга. |
| `get_mutation_count_distribution(include_reference=False)` | Ребро | Число записанных событий; необходимо подтвердить их семантику. |
| `get_clade_size_distribution(mode="leaves", include_leaves=True)` | Узел | Число листьев или всех узлов (`nodes`) в поддереве. |
| `get_carrier_distribution(mode="total")` | Узел | Прямые (`direct`) или суммарные назначения. |
| `get_polytomies(min_children=3)` | Узел | Словарь узлов с указанным минимумом детей. |
| `get_diameter()` | Дерево | Максимальное расстояние между двумя узлами в рёбрах. |
| `get_statistics(include_reference=False)` | Дерево | Сводный словарь и все основные распределения. |

### Сводный отчёт

| Раздел | Содержание |
| --- | --- |
| `topology` | Размер, корень, листья, внутренние узлы, одиночные потомки, политомии, глубина, диаметр. |
| `branches` | Число известных и неизвестных длин, их сумма и среднее. |
| `mutations` | Подтверждение семантики, покрытие аннотациями, сумма и среднее число событий. |
| `samples` | Число зарегистрированных, размещённых, неразмещённых и занятых узлов. |
| `distributions` | Распределения степени, глубины, длин, событий, клад и носителей. |
| `polytomies` | Список детей каждого узла с политомией. |

```python
stats = graph.get_statistics()
assert stats["topology"]["n_nodes"] == 5
assert stats["topology"]["diameter"] == 2
assert graph.get_depth_distribution() == {0: 1, 1: 1, 2: 3}
assert graph.get_clade_size_distribution() == {1: 3, 3: 2}
```

Для искусственного дерева в быстром старте диаметр равен 2 (между двумя листьями либо корнем и листом). Нулевые длины и пустые списки событий учитываются, неизвестные — исключаются. Если семантика событий не подтверждена, сводка возвращает `None` в соответствующих полях. Параметр `include_reference` относится к статистике рёбер, но не исключает референс из топологии, размеров клад или числа носителей.

### Сложность и интерпретация

Глубина и диаметр вычисляются обходами, размеры клад и суммарные носители — обратным топологическим суммированием. Основные обходы линейны по размеру дерева; для мутаций дополнительно проверяются строки событий, для распределений сортируются уникальные значения. Число носителей не эквивалентно размеру клады. Политомия не обязательно означает ошибочную реконструкцию. Частота событий не является оценкой мутабельности без эволюционной экспозиции.

---

## Экспорт результатов

Модуль `graph_export.py` предоставляет восемь публичных методов. Экспорт не выполняет автоматически структурную или биологическую валидацию и не пересчитывает сохранённые счётчики.

| Метод | Возвращает | Содержание |
| --- | --- | --- |
| `to_newick(filepath=None, use_names=False)` | `str` | Топология и известные длины ветвей. |
| `to_graphml(filepath)` | `Path` | Граф с JSON-кодированными атрибутами. |
| `to_json(filepath=None, indent=2)` | `dict[str, Any]` | Версионированное унифицированное представление. |
| `to_nodes_dataframe()` | `pd.DataFrame` | Строка на узел; ID в `node_id`. |
| `to_edges_dataframe()` | `pd.DataFrame` | Строка на ребро; `source`, `target`. |
| `to_samples_dataframe()` | `pd.DataFrame` | Строка на размещённый образец; `sample_id`, `node_id`. |
| `to_tsv(output_dir)` | `dict[str, Path]` | `nodes.tsv`, `edges.tsv`, `samples.tsv`. |
| `to_networkx(copy=True)` | `nx.DiGraph` | Глубокая копия либо исходный граф. |

### Newick

По умолчанию используются идентификаторы узлов; `use_names=True` выбирает атрибут `name` с запасным вариантом ID. Имена экранируются, должны быть уникальными после преобразования в строки. Неизвестные длины опускаются, нули сохраняются; некорректные длины вызывают исключение. Корневая длина берётся из `root_branch_length`. Newick не хранит мутационные события и назначения. Числовые метки внутренних узлов некоторые программы трактуют как поддержку.

### JSON и GraphML

JSON использует схему версии 1: `schema_version`, `directed`, `graph`, `nodes`, `edges`, `samples`. В `graph` сохраняются корень, референс, последовательности, флаги, реестр и прочие метаданные. Каждая запись `nodes` имеет `id` и `attributes`, запись `edges` — `source`, `target`, `attributes`, запись `samples` — `sample_id`, `node_id`.

```json
{
  "schema_version": 1,
  "directed": true,
  "graph": {"root": "R", "reference": "rCRS", "registered_samples": ["s1"]},
  "nodes": [{"id": "R", "attributes": {"assigned_samples": ["s1"]}}],
  "edges": [],
  "samples": [{"sample_id": "s1", "node_id": "R"}]
}
```

Это сокращённая иллюстрация структуры, а не полный выход метода. Поддерживаются строки, целые и конечные вещественные числа, `bool`, `None`, `Seq`, `MutableSeq`, `Path`, списки, кортежи, множества и словари со строковыми ключами. Множества сериализуются в детерминированно отсортированные массивы. Типы последовательностей и контейнеров не восстанавливаются автоматически. Переносимые ID узлов в JSON/GraphML — строки и целые числа (не `bool`).

GraphML использует технические ID `n0`, `n1`, …; исходный ID хранится в JSON-строке `node_id`. Поля `attr_*` содержат JSON-кодированные значения, метаданные и назначения — `export_metadata` и `export_samples`. После `nx.read_graphml()` необходима отдельная декодировка. Обратный импорт унифицированного JSON и GraphML в `PhylogeneticGraph` не реализован.

### Таблицы и NetworkX

Таблицы сохраняют произвольные атрибуты; коллизии зарезервированных столбцов вызывают исключение. Вложенные атрибуты узлов и рёбер глубоко копируются. TSV кодирует сложные значения JSON, `None` — `null`, пропущенную ячейку — пустой строкой. TSV не является типизированным форматом восстановления объекта; в частности, строковые и числовые ID после чтения могут потребовать явного определения типов.

`to_networkx()` копирует непосредственно `self.G`, а не всё состояние экземпляра. Последовательности, не сохранённые в графе, могут отсутствовать в копии. `copy=False` открывает доступ к исходному изменяемому объекту.

### Рекомендуемый сценарий

```python
assert graph.validate()["valid"]
assert graph.validate_assignments()["valid"]
graph.calculate_carrier_counts()
graph.to_json("results/tree.json")
graph.to_newick("results/tree.nwk")
graph.to_graphml("results/tree.graphml")
graph.to_tsv("results/tables")
```

> **Конфиденциальность**
> JSON, GraphML и TSV могут содержать идентификаторы образцов, последовательности и исходные метаданные. Не размещайте их в публичном репозитории и в директории сайта. Для публикации используйте только искусственные примеры или проверенные обезличенные данные.


---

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

### Проверка размещений и изменений

```python
assert graph.validate()["valid"]
assert graph.validate_assignments()["valid"]
graph.calculate_carrier_counts()
```

| Уровень | Что проверяется | Чего не доказывает |
| --- | --- | --- |
| Структура | Топология, метаданные корня, обязательные поля | Истинность филогении |
| Мутационный путь | Координаты, последовательность событий, согласованность состояний | Полноту событий и уникальность истории |
| Назначения | Согласованность индекса, реестра и атрибутов | Правильность биологической классификации |
| Независимые данные | Сопоставление реконструкции с наблюдаемыми последовательностями | Отсутствие всех смещений источника |

Для интеграционных тестов см. сопровождение.

---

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
8. **Валидация реальных данных.** Интеграционные тесты и проверенные примеры используют искусственные деревья. Реальные файлы YFull, mitoLEAF и rCRS не предоставлены для этой проверки. Полное тестовое покрытие не заявляется.

9. **Назначения и счётчики.** Кэшированные числа носителей не автоматически обновляются при каждом изменении. Перед экспортом пересчитывайте их. При прямых изменениях NetworkX индекс может рассогласоваться.
10. **Преобразования.** Сжатие и удаление ветвей теряют часть исходных атрибутов. Переукоренение требует подтверждённых событий и не устанавливает биологическую укоренённость.
11. **Экспорт.** Обратного импорта схемы JSON версии 1 пока нет. GraphML кодирует атрибуты JSON-строками. TSV не гарантирует сохранение типов. 
12. **Модульная архитектура.** Отложенные аннотации с `TYPE_CHECKING` могут требовать явного пространства имён при `typing.get_type_hints()`. Справочник сайта строится из синтаксического дерева Python, не импортируя модули.

---

## Архитектура и сопровождение

### Структура модулей

| Модуль | Класс | Методов (включая внутренние) | Назначение |
| --- | --- | ---: | --- |
| `graph.py` | `PhylogeneticGraph` | 9 | Основной класс |
| `graph_import.py` | `GraphImport` | 5 | Импорт |
| `graph_topology.py` | `GraphTopology` | 20 | Топология |
| `graph_validation.py` | `GraphValidation` | 10 | Структурная валидация |
| `graph_mutations.py` | `GraphMutations` | 20 | Мутационные операции |
| `graph_samples.py` | `GraphSamples` | 11 | Размещение образцов |
| `graph_transformations.py` | `GraphTransformations` | 12 | Преобразования |
| `graph_statistics.py` | `GraphStatistics` | 11 | Статистика |
| `graph_export.py` | `GraphExport` | 12 | Экспорт |

Всего 110 методов. Основной класс наследует восемь классов-примесей, которые обращаются к общему состоянию `self`. Публичный импорт не изменён. Внутренние методы (с префиксом `_`) не являются стабильным интерфейсом.

### Проверки

```bash
python -m unittest discover -s tests -p test_graph_refactor.py -v
```

Контрольный запуск 19 декабря 2026 года: 7 интеграционных тестов пройдены (Python 3.13.5, NetworkX 3.6.1, Biopython 1.86, pandas 2.2.3). Проверены топология, мутации, назначения, статистика, копирование и поддеревья, преобразования, импорт и экспорт. Это не полное покрытие и не проверка реальных данных.

### Обновление документации

Руководство находится в `docs_site/`. Справочник API генерируется скриптом `tools/generate_graph_api.py` из сигнатур и docstring в `utils/graph*.py`. Он не запускает код класса и не требует установки биоинформатических зависимостей.

```bash
python tools/generate_graph_api.py
mkdocs build --strict
```

При изменении поведения метода обновите его документацию, добавьте тест и при необходимости внесите решение в исследовательский журнал. Журнал решений не публикуется автоматически на сайте: его следует отдельно проверить на конфиденциальность.
