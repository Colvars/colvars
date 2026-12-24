import re

def parse_Colvars_log(filename):
    global_conf = {}
    global_conf['parent'] = global_conf # top-level object is own parent
    level = prev_level = 0

    colvars = list()
    biases = list()
    current = global_conf

    with open(filename) as file:
        for line in file:
            if re.match(r'^colvars:\s+Reading new configuration:', line):
                level = 0
                current = global_conf
                continue

            if re.match(r'^colvars:\s+Initializing a new collective variable.', line): # colvar
                level = 1
                current = {}
                current['children'] = list()
                colvars.append(current)
                print(f'New colvar at level {level}')
                continue

            match = re.match(r'^colvars:\s+Initializing a new "(.*)" instance.$', line) # Bias
            if match:
                key = match.group(1).strip()
                level = 1
                print(f'New bias {key} at level {level}')
                current = {}
                current['key'] = key
                biases.append(current)
                continue

            match = re.match(r'^colvars:(\s+)Initializing a new "(.*)" component.$', line) # component
            if match:
                prev_level = level
                level = (len(match.group(1))-1) // 2
                if level == 1: # Top-level CVCs are not indented
                    level = 2
                key = match.group(2).strip()

                print(f'New cvc {key} at level {level}')
                if level > prev_level:
                    parent = current
                elif level < prev_level:
                    parent = parent['parent']

                parent['children'].append({})
                current = parent['children'][-1]
                current['key'] = key
                current['children'] = list()

                continue

            match = re.match(r'^colvars:(\s+)Initializing atom group "(.*)".$', line) # atom group
            if match:
                prev_level = level
                level = (len(match.group(1))-1) // 2
                key = match.group(2).strip()

                print(f'New atom group {key} at level {level}')
                if level > prev_level:
                    parent = current
                elif level < prev_level:
                    parent = parent['parent']

                parent['children'].append({})
                current = parent['children'][-1]
                current['key'] = key

                continue

            match = re.match(r'^colvars:\s+#\s+(\w+) = (.*?)\s*(?:\[default\])?$', line) # key-value pair
            if match:
                key = match.group(1)
                value = match.group(2).strip(' "')  # Extract key and value, remove extra spaces
                current[key] = value  # Add to dictionary
                continue

    return global_conf, colvars, biases