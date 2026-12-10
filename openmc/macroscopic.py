import warnings

from openmc.checkvalue import check_type


class Macroscopic(str):
    """A Macroscopic object that can be used in a material.

    .. deprecated:: 0.16.1
        Pass the data set name directly to
        :meth:`openmc.Material.add_macroscopic`.

    Parameters
    ----------
    name : str
        Name of the macroscopic cross section data set.

    Attributes
    ----------
    name : str
        Name of the macroscopic cross section data set.

    """

    def __new__(cls, name):
        check_type('name', name, str)
        return super().__new__(cls, name)

    def __init__(self, *args, **kwargs):
        # Copying and unpickling reconstruct the string through __new__.
        warnings.warn(
            "The Macroscopic class is deprecated. Pass the data set name "
            "directly to openmc.Material.add_macroscopic().",
            category=DeprecationWarning, stacklevel=2
        )

    @property
    def name(self):
        return self
