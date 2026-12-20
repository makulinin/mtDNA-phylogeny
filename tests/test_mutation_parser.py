import pytest

from utils.mutation_parser import MutationKind, parse_mitoleaf, parse_yfull


@pytest.mark.parametrize("parser,raw,kind", [
    (parse_yfull, "A73G", MutationKind.SUBSTITUTION),
    (parse_mitoleaf, "73G", MutationKind.SUBSTITUTION),
    (parse_mitoleaf, "A263", MutationKind.RCRS_RETURN),
    (parse_mitoleaf, "T152", MutationKind.RCRS_RETURN),
    (parse_mitoleaf, "16181M", MutationKind.AMBIGUOUS),
    (parse_mitoleaf, "16519Y", MutationKind.AMBIGUOUS),
    (parse_mitoleaf, "315.1c", MutationKind.INSERTION),
    (parse_mitoleaf, "309.2C", MutationKind.INSERTION),
    (parse_mitoleaf, "498-", MutationKind.DELETION),
    (parse_yfull, "A248d", MutationKind.DELETION),
    (parse_yfull, "T182C!", MutationKind.SUBSTITUTION),
    (parse_yfull, "C182T!!", MutationKind.SUBSTITUTION),
    (parse_yfull, "!G15649A", MutationKind.PREFIXED),
    (parse_yfull, "A451AT", MutationKind.COMPLEX),
    (parse_yfull, "AT451A!", MutationKind.COMPLEX),
    (parse_yfull, "15940T!", MutationKind.UNKNOWN),
    (parse_mitoleaf, "-5899.1", MutationKind.UNKNOWN),
    (parse_mitoleaf, "16193c", MutationKind.UNKNOWN),
])
def test_source_formats(parser, raw, kind):
    mutation = parser(raw)
    assert mutation.raw == raw
    assert mutation.kind == kind


def test_parsed_fields():
    event = parse_mitoleaf("A263")
    assert (event.position, event.ref, event.alt) == (263, None, "A")
    inserted = parse_mitoleaf("315.1c")
    assert (inserted.position, inserted.insertion_index, inserted.alt) == (315, 1, "c")
    assert parse_yfull("C182T!!").annotation == "!!"
    assert parse_yfull("!G15649A").annotation == "!"
    assert parse_mitoleaf("-5899.1").position is None
