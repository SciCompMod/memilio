import numpy as np
import memilio.simulation as mio
import memilio.simulation.osecir as osecir

# Kleines Modell mit einer Altersgruppe
model = osecir.Model(1)
age = mio.AgeGroup(0)

model.parameters.TimeExposed[age] = 3.335
model.parameters.TimeInfectedNoSymptoms[age] = 2.74
model.parameters.TimeInfectedSymptoms[age] = 7.0
model.parameters.TimeInfectedSevere[age] = 5.0
model.parameters.TimeInfectedCritical[age] = 7.0

model.parameters.RelativeTransmissionNoSymptoms[age] = 1.0
model.parameters.TransmissionProbabilityOnContact[age] = 0.06
model.parameters.RecoveredPerInfectedNoSymptoms[age] = 0.25
model.parameters.RiskOfInfectionFromSymptomatic[age] = 0.25
model.parameters.MaxRiskOfInfectionFromSymptomatic[age] = 0.5
model.parameters.SeverePerInfectedSymptoms[age] = 0.02
model.parameters.CriticalPerSevere[age] = 0.075
model.parameters.DeathsPerCritical[age] = 0.05

# Ausgangskontaktmatrix: 10 Kontakte
contacts = model.parameters.ContactPatterns.cont_freq_mat
contacts[0].baseline = np.array([[10.0]])

# Ab Tag 2: Reduktion um 50 %
contacts.add_damping(
    mio.Damping(
        coeffs=np.array([[0.5]]),
        t=2.0,
        level=0,
        type=0,
    )
)

# Anfangspopulation
model.populations[age, osecir.InfectionState.Exposed] = 10
model.populations[age, osecir.InfectionState.InfectedNoSymptoms] = 10
model.populations.set_difference_from_group_total_AgeGroup(
    (age, osecir.InfectionState.Susceptible),
    10_000,
)
model.apply_constraints()

# Wert nach der gesetzten Dämpfung, aber vor der Parameterstudie
before = float(contacts.get_matrix_at(3.0)[0, 0])

graph = osecir.ModelGraph()
graph.add_node(0, model)

study = osecir.GraphParameterStudy(graph, 0.0, 4.0, 0.5, 1)
graph_run = study.run()[0]

# Kontaktmatrix des tatsächlich simulierten Modells
simulated_model = graph_run.get_node(0).property.model
after = float(
    simulated_model.parameters.ContactPatterns.cont_freq_mat
    .get_matrix_at(3.0)[0, 0]
)

print(f"Vor der Parameterstudie: {before:.2f}")
print(f"In der Simulation:      {after:.2f}")