import re

class QueryStringProcessingError(ValueError):
    """Raised when a malformed or oversized query string is received (a client error)."""


class DatatablesQueryStringProcessor:
    MAX_ARRAY_INDEX = 500  # Prevent unbounded memory allocation from large array indices

    def __init__(self, request):
        """Initializes a DatatablesQueryStringProcessor instance and begins processing."""
        try:
            query_params = request.query_params
        except AttributeError:
            query_params = request.GET
        self.query_set = self._process_query_string(query_params)

    def _process_query_string(self, query_dict):
        """Parse the keys in the request.query_params dictionary containing the key/value pairs from DataTables AJAX query string

        Parse the data structures encoded in the query string into true python data structures, handling both dictionary and array types.
            :param query_dict: The query string parameters from the request, typically a dictionary-like object.
            :return: A nested dictionary representing the structured query parameters.
        """
        query_set = {}
        for key, value in query_dict.items():
            sub_keys = re.findall(r'([^\[\]]+)', key)
            current_level = query_set
            for (i, sub_key) in enumerate(sub_keys):
                is_index = sub_key.isdigit()
                # A numeric sub key addresses a list, any other sub key addresses a dictionary. If the same name was
                # already used as a scalar or as the other container type, the query string is malformed.
                expected_type = list if is_index else dict
                if not isinstance(current_level, expected_type):
                    raise QueryStringProcessingError(
                        f"Conflicting use of '{key}': '{sub_key}' cannot be applied to a "
                        f"{type(current_level).__name__} value."
                    )
                if is_index:
                    sub_key = int(sub_key)
                    # Reject array indices above the limit to prevent unbounded allocation
                    if sub_key > self.MAX_ARRAY_INDEX:
                        raise QueryStringProcessingError(
                            f"Array index {sub_key} exceeds the maximum of {self.MAX_ARRAY_INDEX}."
                        )
                    # Ensure the list has enough elements
                    while len(current_level) <= sub_key:
                        current_level.append(None)

                # If it's the last sub_key, assign the value
                if i == len(sub_keys) - 1:
                    # Flatten the value if it's a list with a single element
                    if isinstance(value, list) and len(value) == 1:
                        value = value[0]
                    current_level[sub_key] = value
                else:
                    # Initialise the child as a list or dict based on the next sub_key, unless it already exists
                    existing = current_level[sub_key] if is_index else current_level.get(sub_key)
                    if existing is None:
                        current_level[sub_key] = [] if sub_keys[i+1].isdigit() else {}
                    # Move to the next level in the hierarchy
                    current_level = current_level[sub_key]

        return query_set