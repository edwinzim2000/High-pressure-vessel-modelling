import numpy as np
import logging
pi = np.pi

logger_ref = logging.getLogger('ref')

def truncated_cone_volume(z0, z1, r0, r1):
    return (1 / 3) * pi * (r0**2 + r0 * r1 + r1**2) * (z1 - z0)

def truncated_cone_area(z0,z1,r0,r1):
    return np.pi * (r0 + r1) * np.sqrt((z1 - z0)**2 + (r1 - r0)**2 )

def volume_shell(z_i, r_i, z_o, r_o):
    v = 0.0
    for k in range(len(z_o) - 1):
        if z_o[k + 1] > z_o[k]:
            v += truncated_cone_volume(z_o[k], z_o[k + 1], r_o[k], r_o[k + 1])
            v -= truncated_cone_volume(z_i[k], z_i[k + 1], r_i[k], r_i[k + 1])
    return v

def piecewise_interpolation(x_in, y_in, x_interp):
    # Initialize an array to store interpolated values
    y_interp = np.zeros(len(x_interp))
    # Loop through each point to be interpolated
    for i in range(len(x_interp)):
        # Loop through each interval in the given data
        for j in range(len(x_in) - 1):
            # Check if the point to be interpolated lies within the current interval
            if x_in[j] <= x_interp[i] <= x_in[j + 1]:
                # Linear interpolation formula
                m_interp = ((x_interp[i] - x_in[j + 1]) * y_in[j] + 
                            (x_in[j] - x_interp[i]) * y_in[j + 1]) / (x_in[j] - x_in[j + 1])
                # Store the interpolated value in the result array
                y_interp[i] = m_interp
                # Break the inner loop since the point has been interpolated
                break
    # Return the array of interpolated values
    return y_interp


def shift_non_nan_to_start(arr):
    new_arr = np.full_like(arr, np.nan)
    for i, row in enumerate(arr):
        non_nan_elements = row[~np.isnan(row)]
        new_arr[i, :len(non_nan_elements)] = non_nan_elements
    return new_arr

def remove_trailing_nans(matrix):
    # Determine the maximum length of non-NaN sequences
    max_length = max(np.sum(~np.isnan(row)) for row in matrix)
    
    # Create a new matrix with the same shape    
    result = matrix[:matrix.shape[0],:max_length]
    
    return result


def find_stress_max_index(stress_array, stress_type):
    """
    Find the indices of maximum stress values in a stress array based on stress type.
    
    Args:
        stress_array: numpy array containing stress values
        stress_type: string indicating type of stress ('stress_11', 'stress_22', etc.)
    
    Returns:
        numpy array with indices of maximum stress values
    """

    # For normal stress components
    if stress_type in ['stress_11', 'stress_22', 'stress_33']:
        # Compare absolute values of max and min stress
        # Return index of max where |max| >= |min|, otherwise return index of min
        stress_max_index = np.where(
            np.abs(np.nanmax(stress_array, axis=(0))) >= np.abs(np.nanmin(stress_array, axis=(0))),
            np.nanargmax(stress_array, axis=(0)),
            np.nanargmin(stress_array, axis=(0))
        )
    # For shear stress components
    elif stress_type in ['stress_12', 'stress_13', 'stress_23']:
        # Return index of maximum absolute stress value
        stress_max_index = np.nanargmax(np.abs(stress_array), axis=(0))

    return stress_max_index


# Creates a copy of an object containing only specified attributes
# def create_partial_copy(obj, attributes_to_keep=['composite']):
#     # Create new instance of same class as original object
#     partial_copy = obj.__class__()
#     # Copy specified attributes
#     for attr in attributes_to_keep:
#         if hasattr(obj, attr):
#             setattr(partial_copy, attr, getattr(obj, attr))
#     return partial_copy

def create_partial_copy(obj, attributes_to_keep=['composite']):
    """Creates a copy of an object containing only specified attributes, supporting nested paths"""
    partial_copy = obj.__class__()
    
    for attr_path in attributes_to_keep:
        # Handle nested attributes using dot notation
        parts = attr_path.split('.')
        src = obj
        dst = partial_copy
        
        # Navigate through all but the last part
        for part in parts[:-1]:
            if not hasattr(src, part):
                continue
                
            # Create nested structure in partial copy
            if not hasattr(dst, part):
                setattr(dst, part, src.__class__())
            src = getattr(src, part)
            dst = getattr(dst, part)
            
        # Set final attribute
        if hasattr(src, parts[-1]):
            setattr(dst, parts[-1], getattr(src, parts[-1]))
            
    return partial_copy


# When a object is initialized and its attributes interact with other objects
# and then a previous instance of that object is loaded this function updates
# all the variables in the current object with the variables in the loaded object
# to preserve references.
# The function is recursive and can handle nested objects.
def update_recursive(current_obj, new_obj):

    if new_obj is None:
        return

    """Recursively update object attributes while preserving references"""
    if isinstance(current_obj, np.ndarray):
        if current_obj.shape != new_obj.shape:
            current_obj.resize(new_obj.shape, refcheck=False)
        np.copyto(current_obj, new_obj)
        return
    
    if isinstance(current_obj, (int, float, str)):
        return new_obj
    
    if isinstance(current_obj, list):
        current_obj[:] = new_obj
        return
    
    if isinstance(current_obj, tuple):
        # Tuples are immutable so return a mutable version (list) from new_obj.
        return [update_recursive(item, new_item) for item, new_item in zip(current_obj, new_obj)]

    if isinstance(current_obj, dict):
        current_obj.clear()
        current_obj.update(new_obj)
        return
    
    # Handle custom objects
    for attr, value in new_obj.__dict__.items():
        if hasattr(current_obj, attr):
            current_val = getattr(current_obj, attr)
            if isinstance(current_val, (np.ndarray, list, dict, tuple)) or \
            (hasattr(current_val, '__dict__') and not isinstance(current_val, type)):
                update_recursive(current_val, value)
            else:
                setattr(current_obj, attr, value)
        else:
            setattr(current_obj, attr, value)

def remove_nan_rows_columns_from_2d_numpy_array(array):
    # Remove rows and columns that are all NaN
    # Get boolean masks for non-NaN rows and columns
    valid_rows = ~np.isnan(array).all(axis=1)  # axis=1 checks across columns
    valid_cols = ~np.isnan(array).all(axis=0)  # axis=0 checks across rows

    # Apply the masks to keep only rows/columns with at least one non-NaN value
    cleaned_data = array[valid_rows][:, valid_cols]

    return cleaned_data