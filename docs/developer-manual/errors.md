# Developer Manual - Exceptions (calins.exceptions)

All the custom errors (formerly in *errors.py*) derive from *CalinsError*, whose message is also written to the log file. They are available at the top level (e.g. `cl.UserInputError`):
- *EmptyParsingError*: raised when data acquisition and formatting result in an empty vector/matrix (formatting/construction error);
- *DimError*: raised when the dimensions of multiple vectors/matrices are inconsistent for matrix multiplications;
- *SensInputError*: raised when sensitivity data are not in the correct format for acquisition and formatting;
- *UserInputError*: raised when a user argument has a wrong type or value;
- *MissingDataError*: raised when requested data do not exist.