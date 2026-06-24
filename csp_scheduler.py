from constraint import AllDifferentConstraint, Problem


def ac3_preprocessing(domains, binary_constraints):
    """Riduce i domini tramite consistenza degli archi (AC-3)."""
    queue = [(xi, xj, constraint) for (xi, xj), constraint in binary_constraints.items()]

    def revise(xi, xj, constraint):
        revised = False
        domain_xi = domains[xi]
        domain_xj = domains[xj]
        new_domain = []

        for a in domain_xi:
            satisfies = any(constraint(a, b) for b in domain_xj)
            if satisfies:
                new_domain.append(a)
            else:
                revised = True
        if revised:
            domains[xi] = new_domain
        return revised

    while queue:
        xi, xj, constraint = queue.pop(0)
        if revise(xi, xj, constraint):
            if not domains[xi]:
                return domains
            for xk, xk2, constraint_k in list(queue):
                if xk2 == xi and xk != xj:
                    queue.append((xk, xi, constraint_k))
    return domains


def mrv_ordering(domains):
    """Ordina le variabili secondo la minima dimensione del dominio (MRV)."""
    return sorted(domains.keys(), key=lambda var: len(domains[var]))


def build_initial_domains(drug_list, patient_risk_factors):
    """Crea domini discreti espliciti per ogni farmaco e applica vincoli unari."""
    base_slots = [0, 6, 12, 18, 21]
    domains = {}

    for drug in drug_list:
        name = drug.get("name")
        if name is None:
            raise ValueError("Ogni farmaco deve avere una chiave 'name'.")
        domains[name] = list(base_slots)

    if patient_risk_factors.get("has_renal_risk_high") == 1:
        for drug in drug_list:
            name = drug["name"]
            if drug.get("high_renal_risk") or name == "Aminoglicoside":
                domains[name] = [slot for slot in domains[name] if slot <= 18]
    return domains


def build_binary_constraints(drug_list):
    """Definisce i vincoli binari tra coppie di farmaci."""
    binary_constraints = {}

    def min_distance_constraint(min_hours):
        return lambda a, b: abs(a - b) >= min_hours

    for drug in drug_list:
        name = drug["name"]
        interval = drug.get("min_interval", 6)
        incompatible = drug.get("incompatible_with", []) or []
        for other in incompatible:
            if (other, name) in binary_constraints:
                continue
            binary_constraints[(name, other)] = min_distance_constraint(interval)
            binary_constraints[(other, name)] = min_distance_constraint(interval)

    return binary_constraints


def schedule_patient_therapies(drug_list, patient_risk_factors):
    """Determina una schedulazione oraria ottimale rispettando i vincoli CSP."""
    if not isinstance(drug_list, list):
        raise ValueError("drug_list deve essere una lista di dizionari.")

    domains = build_initial_domains(drug_list, patient_risk_factors)
    binary_constraints = build_binary_constraints(drug_list)

    reduced_domains = ac3_preprocessing(domains.copy(), binary_constraints)

    problem = Problem()
    ordered_vars = mrv_ordering(reduced_domains)

    for var in ordered_vars:
        if not reduced_domains[var]:
            return {"error": f"Dominio vuoto per il farmaco {var} dopo l'AC-3."}
        problem.addVariable(var, reduced_domains[var])

    problem.addConstraint(AllDifferentConstraint())

    for (xi, xj), constraint in binary_constraints.items():
        if xi in reduced_domains and xj in reduced_domains:
            problem.addConstraint(constraint, (xi, xj))

    solutions = problem.getSolutions()
    if not solutions:
        return {
            "error": "Nessuna schedulazione valida trovata con i vincoli forniti.",
            "domains_after_ac3": reduced_domains,
        }

    optimal_solution = min(solutions, key=lambda sol: sum(sol.values()))
    return {
        "schedule": optimal_solution,
        "domains_before_ac3": domains,
        "domains_after_ac3": reduced_domains,
    }


if __name__ == '__main__':
    drug_list = [
        {
            "name": "Paracetamolo",
            "incompatible_with": ["Ibuprofene"],
            "min_interval": 6,
        },
        {
            "name": "Ibuprofene",
            "incompatible_with": ["Paracetamolo"],
            "min_interval": 6,
        },
        {
            "name": "Aminoglicoside",
            "high_renal_risk": True,
            "min_interval": 12,
        },
    ]
    patient_risk_factors = {"has_renal_risk_high": 1}

    domains = build_initial_domains(drug_list, patient_risk_factors)
    binary_constraints = build_binary_constraints(drug_list)
    reduced_domains = ac3_preprocessing(domains.copy(), binary_constraints)

    print("Domini originali:")
    for drug, domain in domains.items():
        print(f"  {drug}: {domain}")

    print("\nDomini ridotti dall'AC-3:")
    for drug, domain in reduced_domains.items():
        print(f"  {drug}: {domain}")

    result = schedule_patient_therapies(drug_list, patient_risk_factors)
    print("\nSchedulazione finale ottimizzata:")
    print(result["schedule"] if "schedule" in result else result)
