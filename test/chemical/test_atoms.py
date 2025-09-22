"""Testing the functionality implemented in enzy_htp.chemical.atoms.py

Author: Chris Jurich <chris.jurich@vanderbilt.edu>
Date: 2022-06-17
"""
import enzy_htp.chemical as chem


def is_close(v1: float, v2: float, eps: float = 0.001) -> bool:
    """Checks if two floating point numbers are close enough to be equal.

    Args:
        v1: The first floating point number.
        v2: The second floating point number.
        eps: The allower difference between the two numbers, default is 0.001.

    Returns:
        Whether the two floating point numbers are roughly equivalent.
    """
    return abs(v1 - v2) <= eps


def test_get_h_bond_length_valid_inputs():
    """Testing that the correct h-bond values are supplied for defined values."""
    assert is_close(chem.get_h_bond_length("C"), 1.07)
    assert is_close(chem.get_h_bond_length("N"), 1.0)


def test_get_h_bond_length_invalid_inputs():
    """Testing that the value of -1.0 is supplied for undefined values."""

    for ch in list("ABDEFHGIJKLMOPQRSTUVWXYZ"):
        assert is_close(chem.get_h_bond_length(ch), -1.0)


def test_get_valid_generic_atom_name():
    """Test using a made up atom list. make sure unique names are generated and orders are not changed"""
    test_atom_names = ["N", "H", "O", "C", "N", "H", "O", "C", "N", "H", "O", "C", "P"]
    assert chem.get_valid_generic_atom_name(test_atom_names) == ['N', 'H', 'O', 'C', 'N1', 'H1', 'O1', 'C1', 'N2', 'H2', 'O2', 'C2', 'P']


def test_get_x_x_bond_length_valid_inputs():
    """Testing that the correct X-X bond values are supplied for defined values."""
    # Test values that exist in the X_X_BOND_LENGTH dictionary
    assert is_close(chem.get_x_x_bond_length("C", "C"), 1.5)
    assert is_close(chem.get_x_x_bond_length("C", "N"), 1.5)
    assert is_close(chem.get_x_x_bond_length("C", "O"), 1.5)
    assert is_close(chem.get_x_x_bond_length("C", "S"), 1.8)
    
    # Test order independence (should give same result regardless of order)
    assert is_close(chem.get_x_x_bond_length("N", "C"), 1.5)
    assert is_close(chem.get_x_x_bond_length("O", "C"), 1.5)
    assert is_close(chem.get_x_x_bond_length("S", "C"), 1.8)


def test_get_x_x_bond_length_invalid_inputs():
    """Testing that the default value is supplied for undefined bond pairs."""
    # Test with default -1.0
    assert is_close(chem.get_x_x_bond_length("X", "Y"), -1.0)
    assert is_close(chem.get_x_x_bond_length("P", "F"), -1.0)
    assert is_close(chem.get_x_x_bond_length("N", "N"), -1.0)  # Not defined in current X_X_BOND_LENGTH
    
    # Test with custom default
    assert is_close(chem.get_x_x_bond_length("X", "Y", default=2.0), 2.0)
    assert is_close(chem.get_x_x_bond_length("P", "F", default=1.75), 1.75)
