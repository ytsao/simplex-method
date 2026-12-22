* The problem built by hand in main.cpp, in MPS format.
NAME          EXAMPLE
OBJSENSE
    MAX
ROWS
 N  obj
 L  cons1
 L  cons2
 L  cons3
COLUMNS
    x1        obj       -2.0       cons1     -3.0
    x1        cons2     -4.0       cons3     -1.0
    x2        obj       -1.0       cons1     -1.0
    x2        cons2     -3.0       cons3     -2.0
RHS
    RHS       cons1     -3.0       cons2     -6.0
    RHS       cons3     -3.0
ENDATA
