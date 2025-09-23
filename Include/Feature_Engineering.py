import numpy as np
import polars as pl

transformations = {
    "angle": ["np.sin(x)", "np.cos(x)", "np.tan(x)"],
    "non_angle": ["x", "x**2", "np.sqrt(x)", "np.log10(x)", "np.exp(-x)"]
}
operations = {
    "individual": ["x", "y", "+", "*"],
    "combined": ["x", "y", "*"]
}

def Transform(x, transformation, negate, invert):

    if transformation == "np.sin(x)": x_transformed = np.sin(x)
    elif transformation == "np.cos(x)": x_transformed = np.cos(x)
    elif transformation == "np.tan(x)": x_transformed = np.tan(x)
    elif transformation == "x": x_transformed = x
    elif transformation == "x**2": x_transformed = x**2
    elif transformation == "np.sqrt(x)": x_transformed = np.sqrt(x)
    elif transformation == "np.log10(x)": x_transformed = np.log10(x)
    elif transformation == "np.exp(-x)": x_transformed = np.exp(-x)

    if negate:
        x_transformed = -x_transformed
    
    if invert:
        x_transformed = 1/x_transformed

    return x_transformed

def Combine(x, y, operation):

    if operation == "x": feature = x
    elif operation == "y": feature = y
    elif operation == "+": feature = x + y
    elif operation == "*": feature = x * y

    return feature

def Transform_and_Combine(features, transformations, negate, invert, operation):

    x_transformed = Transform(features[0], transformations[0], negate[0], invert[0])
    y_transformed = Transform(features[1], transformations[1], negate[1], invert[1])

    new_feature = Combine(x_transformed, y_transformed, operation)

    return new_feature

def Feature_Label(features, transformations, negate, invert, operation):

    individual_labels = ["", ""]

    for i in range(2):

        individual_labels[i] = f"{features[i]}".join(transformations[i].rsplit("x", 1))

        if invert[i]:
            individual_labels[i] = f"(1/{individual_labels[i]})"

        if negate[i]:
            individual_labels[i] = f"(-{individual_labels[i]})"

    if operation == "x":
        final_feature_label = individual_labels[0]
    elif operation == "y":
        final_feature_label = individual_labels[1]
    else:
        final_feature_label = f"{individual_labels[0]}{operation}{individual_labels[1]}"

    return final_feature_label

def Create_Feature_for_Datasets(datasets, features, transformations, negate, invert, operation):

    feature_label = Feature_Label(features, transformations, negate, invert, operation)

    new_datasets = []

    for dataset in datasets:

        new_dataset = dataset.with_columns(Transform_and_Combine([dataset.get_column(features[0]), dataset.get_column(features[1])], transformations, negate, invert, operation).alias(feature_label)) 

        new_datasets.append(new_dataset)

    return new_datasets
