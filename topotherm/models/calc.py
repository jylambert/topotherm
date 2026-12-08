"""Provides helper functions common to all models."""

__all__ = ["annuity"]


def annuity(rate, lifetime):
    """
    Calculate the annuity factor.

    Parameters
    ----------
    rate : float
        Interest rate.
    lifetime : float
        Number of years.

    Returns
    -------
    float
        Annuity factor.

    Examples
    --------
    Calculate the annuity factor for a 5% interest rate over 10 years:

    >>> annuity(0.05, 10)
    0.129504...

    With a higher interest rate (10%) and the same duration:

    >>> annuity(0.10, 10)
    0.162745...
    """
    a = ((1 + rate) ** lifetime * rate) / ((1 + rate) ** lifetime - 1)
    return a
