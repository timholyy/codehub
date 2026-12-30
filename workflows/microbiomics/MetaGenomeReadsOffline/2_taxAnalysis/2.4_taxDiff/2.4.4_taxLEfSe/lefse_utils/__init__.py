import os, imp


lefse_utils_folder = "/".join(__file__.split("/")[:-1])
# print(lefse_utils_folder)

lefse_format_input_path = os.path.join(lefse_utils_folder, "lefse_format_input.py")
lefse_format_input = imp.load_source("lefse_format_input", lefse_format_input_path)

run_lefse_path = os.path.join(lefse_utils_folder, "run_lefse.py")
run_lefse = imp.load_source("run_lefse", run_lefse_path)

lefse_v2_path = os.path.join(lefse_utils_folder, "lefse_v2.py")
lefse_v2 = imp.load_source("lefse_v2", lefse_v2_path)


for attr in dir(lefse_v2):
    if attr.startswith("__"):
        continue

    setattr(run_lefse, attr, getattr(lefse_v2, attr))
