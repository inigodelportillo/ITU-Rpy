Validation
==========

ITU-Rpy has been validated using the `ITU-R Study Group 3 validation examples <https://www.itu.int/en/ITU-R/study-groups/rsg3/rwp3m/Pages/digprod.aspx>`__ (rev 5.1 and updated ITU-R SG3 validation datasets rev 8.3.1), which provide test cases for parts of Recommendations ITU-R P.453-14, P.530-14/19, P.618-13/14, P.676-12/13, P.836-6, P.837-7/8, P.838-3, P.839-4, P.840-8/9, P.1144-13, P.1510-1, P.1511-1/2/3, P.1623-1, P.1815-1, P.1853-2, P.2108-1/2, P.2109-2, and P.2145-0.

For each part of the recommendation that has a counterpart function in ITU-Rpy, the results of executing the ITU-Rpy function are compared against the values provided in the ITU validation examples. The absolute and relative errors between these two quantities are computed, and each test case is color-coded (green = pass, errors are negligible; red = fail, relative error is above 0.01%).

The links below show the validation results for each of the recommendations:

.. toctree::

    validation/itur453_14
    validation/itur530_14
    validation/itur530_19
    validation/itur618_13
    validation/itur618_14
    validation/itur676_12
    validation/itur676_13
    validation/itur836_6
    validation/itur837_7
    validation/itur837_8
    validation/itur838_3
    validation/itur839_4
    validation/itur840_8
    validation/itur840_9
    validation/itur1144_13
    validation/itur1510_1
    validation/itur1511_1
    validation/itur1511_2
    validation/itur1511_3
    validation/itur1623_1
    validation/itur1815_1
    validation/itur1853_2
    validation/itur2108_1
    validation/itur2108_2
    validation/itur2109_2
    validation/itur2145_0
    validation/end2end