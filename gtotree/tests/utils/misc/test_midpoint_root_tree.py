"""
Midpoint rooting has to keep each support value on the split it was computed for. A value
in newick belongs to the branch above its node, and rerooting reverses the branches between
the old and new roots, so values left on their nodes end up on the wrong splits (around and
below the new root).
"""
import dendropy # type: ignore
import pytest # type: ignore

from gtotree.utils.helper_scripts.gtt_midpoint_root_tree import midpoint_root_tree


def _supports(path):
    """ {split (leaves on the side without the first leaf, by name): [support values]} """
    tree = dendropy.Tree.get(path=path, schema="newick", preserve_underscores=True)
    names = sorted(leaf.taxon.label for leaf in tree.leaf_node_iter())
    ref, everyone = names[0], frozenset(names)
    out = {}
    for node in tree.postorder_internal_node_iter():
        if node.parent_node is None or node.label is None:
            continue
        side = frozenset(leaf.taxon.label for leaf in node.leaf_iter())
        if ref in side:
            side = everyone - side
        out.setdefault(side, set()).add(node.label)
    return out


TREES = {
    # FastTree-style: unrooted, basal trifurcation, a long branch to G puts the midpoint
    # two branches away from where the tree was drawn
    "long_branch": "(A:0.1,B:0.1,((C:0.1,D:0.1)0.91:0.1,((E:0.1,F:0.1)0.72:0.1,"
                   "G:2.0)0.55:0.2)0.83:0.1);",
    # midpoint lands deeper still, inside a supported clade
    "deep": "(A:0.05,B:0.05,(C:0.1,(D:0.1,(E:0.1,(F:0.1,(G:0.1,(H:1.5,I:1.6)99:0.3)"
            "88:0.2)77:0.2)66:0.2)55:0.2)44:0.1);",
    # IQ-TREE-style labels and underscores in names
    "iqtree_labels": "(Gen_A:0.1,Gen_B:0.1,((Gen_C:0.1,Gen_D:0.1)95.2/100:0.1,"
                     "(Gen_E:0.1,Gen_F:3.0)80.1/97:0.2)70/88:0.1);",
}


@pytest.mark.parametrize("name", TREES)
def test_every_support_stays_on_its_split(tmp_path, name):
    src, dst = tmp_path / "in.tre", tmp_path / "out.tre"
    src.write_text(TREES[name] + "\n")
    midpoint_root_tree(str(src), str(dst))

    before, after = _supports(src), _supports(dst)
    assert after == {side: {label} for side, label in
                     ((s, next(iter(v))) for s, v in before.items())}


def test_the_rooted_tree_is_rooted_at_the_midpoint(tmp_path):
    src, dst = tmp_path / "in.tre", tmp_path / "out.tre"
    src.write_text(TREES["long_branch"] + "\n")
    midpoint_root_tree(str(src), str(dst))
    tree = dendropy.Tree.get(path=str(dst), schema="newick", rooting="force-rooted")
    root_kids = {frozenset(l.taxon.label for l in kid.leaf_iter())
                 for kid in tree.seed_node.child_node_iter()}
    assert frozenset({"G"}) in root_kids
