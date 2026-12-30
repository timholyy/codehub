import os, imp


utils_root = "/".join(__file__.split("/")[:-1])

# from q2table import filter_features, filter_samples
q2table_path = os.path.join(utils_root, "q2table.py")
q2table = imp.load_source("q2table", q2table_path)
filter_features = getattr(q2table, "filter_features")
filter_samples = getattr(q2table, "filter_samples")


# from q2rf import nested_cross_validation, _plot_accuracy
q2rf_path = os.path.join(utils_root, "q2rf.py")
q2rf = imp.load_source("q2rf", q2rf_path)
nested_cross_validation = getattr(q2rf, "nested_cross_validation")
_plot_accuracy = getattr(q2rf, "_plot_accuracy")

