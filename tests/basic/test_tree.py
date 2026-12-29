import pytest

from lingpy.basic.tree import Tree, random_tree, _star_tree


def test_star_tree():
    assert _star_tree(list('abc')) == '(a,b,c);'


def test_random_tree():
    taxa = list('abcdefg')

    t1 = Tree(random_tree(taxa, branch_lengths=False))
    t2 = Tree(random_tree(taxa, branch_lengths=True))

    assert sorted(t1.taxa) == sorted(t2.taxa)
    assert str(t1) != str(t2)
    assert ':' in str(t2) and ':' not in str(t1)


@pytest.fixture
def tree():
    return Tree('((a,b),(c,d),e)')


def test_basic(tree):
    assert sorted(tree.taxa) == list('abcde')


def test_getDistanceToRoot(tree):
    assert tree.getDistanceToRoot('a') == 2


def test_get_LCA(tree):
    assert str(tree.get_LCA('a', 'b')) == '(a,b);'


def test_get_distance():
    tree_a = Tree('((a:1,b:1):1,(c:1,d:1):1)')
    tree_b = Tree('((a:1,c:1):1,(b:1,d:1):1)')

    assert tree_a.get_distance(tree_b, 'grf') == 1.0
    assert tree_a.get_distance(tree_b, 'rf') == 1.0
    assert tree_a.get_distance(tree_b, 'symmetric') == 2
    assert tree_a.get_distance(tree_b, 'grf') == 1.0


@pytest.mark.parametrize('name', ['a', 'Old_Norse', 'Old Norse'])
@pytest.mark.parametrize('distance', ['grf', 'rf', 'symmetric'])
def test_get_distance_order_of_taxa(name, distance):
    """the distance must not depend on the order in which the taxa are written"""
    trees = [Tree(t.format(name)) for t in [
        "(('{0}',b),(c,d),e);",
        "((b,'{0}'),e,(d,c));",
        "(e,(c,d),(b,'{0}'));",
    ]]
    other = Tree("((('{0}',b),c),d,e);".format(name))
    expected = {'grf': 0.5, 'rf': 0.5, 'symmetric': 2}[distance]
    for tree_a in trees:
        for tree_b in trees:
            assert tree_a.get_distance(tree_b, distance) == 0
        assert tree_a.get_distance(other, distance) == expected
        assert other.get_distance(tree_a, distance) == expected


@pytest.mark.parametrize('distance', ['grf', 'rf'])
def test_get_distance_node_names(distance):
    """names and support values of inner nodes are not part of the taxon names"""
    tree_a = Tree("((a,b)X,(c,d)0.9,e);")
    tree_b = Tree("((b,a)X,e,(d,c)0.9);")
    assert tree_a.get_distance(tree_b, distance) == 0


@pytest.mark.parametrize('name_a,name_b', [("Maa", "Ma'a"), ("a/x", "a-x")])
@pytest.mark.parametrize('distance', ['grf', 'rf'])
def test_get_distance_similar_names(name_a, name_b, distance):
    """different names must stay different"""
    newick = "((p,{0}),(q,{1}),c);"
    tree_a = Tree(newick.format(name_a, name_b))
    tree_b = Tree(newick.format(name_b, name_a))
    assert tree_a.get_distance(tree_a, distance) == 0
    assert tree_a.get_distance(tree_b, distance) == 1


def test_get_distance_unknown():
    """test failure with unknown distance"""
    with pytest.raises(ValueError):
        Tree('(a,b)').get_distance(Tree('(a,b)'), 'xxx')


def test_init_from_file(test_data):
    tree = Tree(str(test_data / 'phybo.tre'))
    assert len(tree.taxa) == 40, "should have a taxa attribute and 40 tips"


def test_init_from_list():
    tree = Tree(['Simon', 'Mattis', 'Robert'])
    assert len(tree.taxa) == 3, "should have a taxa attribute and 3 tips"
