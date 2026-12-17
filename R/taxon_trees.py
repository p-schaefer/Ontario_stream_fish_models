"""The trees of one taxon, cut from the LightGBM model of all taxa (used by shap_by_parameter() in functions.R).

The model has the taxon as a categorical predictor (feature 0). The trees of one taxon are the model's trees with
every split on the taxon replaced by the branch that taxon follows. They predict exactly what the model predicts for
the taxon, and TreeSHAP of these trees gives the contributions of the other predictors for that taxon, from the
taxon's mean prediction, with no contribution of the taxon.

TreeSHAP averages over the predictors it does not know by the share of the training rows on each side of a split
(the counts in the model). The counts of a kept branch are therefore scaled up to the count of the split it replaces,
so that the remaining splits divide the rows in the same proportions as in the model's tree. Every survey has a row
for each taxon, so the rows on a taxon's side of a split have the same predictor values as the taxon's own rows.
"""

import lightgbm

TAXON_FEATURE = 0
COUNT_SCALE = 100         # counts are whole numbers in the model text: scaled up before rounding to keep the ratios
TREE_ARRAYS = ["split_feature", "split_gain", "threshold", "decision_type", "left_child", "right_child", "leaf_value",
               "leaf_weight", "leaf_count", "internal_value", "internal_weight", "internal_count", "cat_boundaries",
               "cat_threshold"]
WRITTEN = TREE_ARRAYS[:12]  # a cut tree has no categorical split left
COPIED = ["split_feature", "split_gain", "threshold", "decision_type", "internal_value"]


def read_tree(block):
    """The fields of one tree of the model text, arrays as lists of their values as written (never re-printed)."""
    tree = {}
    for line in block.split("\n"):
        if "=" in line:
            key, value = line.split("=", 1)
            tree[key] = value.split(" ") if key in TREE_ARRAYS else value
    return tree


def goes_left(tree, node, code):
    """Whether the taxon with category code `code` takes the left branch of the taxon split `node`."""
    k = int(float(tree["threshold"][node]))
    first = int(tree["cat_boundaries"][k])
    words = int(tree["cat_boundaries"][k + 1]) - first
    if code // 32 >= words:
        return False
    return (int(tree["cat_threshold"][first + code // 32]) >> (code % 32)) & 1 == 1


def cut_tree(tree, code):
    """One tree for the taxon with category code `code`, as a dict of the arrays to write."""
    if int(tree["num_leaves"]) == 1:
        return {"leaf_value": tree["leaf_value"], "split_feature": []}
    feature = [int(v) for v in tree["split_feature"]]
    categorical = [int(v) & 1 == 1 for v in tree["decision_type"]]
    left = [int(v) for v in tree["left_child"]]
    right = [int(v) for v in tree["right_child"]]
    leaf_count = [int(v) for v in tree["leaf_count"]]
    internal_count = [int(v) for v in tree["internal_count"]]
    out = {key: [] for key in WRITTEN}

    def count(node):
        return internal_count[node] if node >= 0 else leaf_count[~node]

    # returns the new index of a node (a leaf as ~index) and its scaled row count
    def build(node, scale):
        while node >= 0 and feature[node] == TAXON_FEATURE and categorical[node]:
            child = left[node] if goes_left(tree, node, code) else right[node]
            scale = scale * count(node) / count(child)
            node = child
        if node < 0:
            rows = max(1, round(leaf_count[~node] * scale * COUNT_SCALE))
            out["leaf_value"].append(tree["leaf_value"][~node])
            out["leaf_weight"].append(repr(float(tree["leaf_weight"][~node]) * scale))
            out["leaf_count"].append(rows)
            return ~(len(out["leaf_value"]) - 1), rows
        new = len(out["split_feature"])
        for key in COPIED:
            out[key].append(tree[key][node])
        for key in ["left_child", "right_child", "internal_weight", "internal_count"]:
            out[key].append(None)
        new_left, rows_left = build(left[node], scale)
        new_right, rows_right = build(right[node], scale)
        out["left_child"][new] = new_left
        out["right_child"][new] = new_right
        out["internal_weight"][new] = repr(float(tree["internal_weight"][node]) * scale)
        out["internal_count"][new] = rows_left + rows_right
        return new, rows_left + rows_right

    build(0, 1.0)
    return out


def write_tree(index, tree, shrinkage):
    """The text of one tree, laid out as LightGBM writes it."""
    lines = ["Tree=" + str(index), "num_leaves=" + str(len(tree["leaf_value"])), "num_cat=0"]
    if len(tree["split_feature"]) == 0:
        lines.append("leaf_value=" + tree["leaf_value"][0])
    else:
        for key in WRITTEN:
            lines.append(key + "=" + " ".join(str(v) for v in tree[key]))
    lines += ["is_linear=0", "shrinkage=" + shrinkage]
    return "\n".join(lines) + "\n\n\n"


def taxon_model_text(model_text, code):
    """The model text of the trees of the taxon with category code `code`."""
    start = model_text.index("\nTree=0\n") + 1
    end = model_text.index("end of trees")
    trees = []
    for index, block in enumerate(model_text[start:end].split("Tree=")[1:]):
        tree = read_tree(block)
        trees.append(write_tree(index, cut_tree(tree, code), tree["shrinkage"]))
    sizes = " ".join(str(len(text.encode("utf-8"))) for text in trees)
    head = "\n".join(("tree_sizes=" + sizes) if line.startswith("tree_sizes=") else line
                     for line in model_text[:start].split("\n"))
    return head + "".join(trees) + model_text[end:]


def taxon_boosters(booster, codes):
    """The trees of each taxon in `codes` (category codes), as LightGBM boosters in the same order."""
    model_text = booster.model_to_string()
    return [lightgbm.Booster(model_str=taxon_model_text(model_text, int(code))) for code in codes]
