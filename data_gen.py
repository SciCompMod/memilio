from memilio.surrogatemodel.GNN import data_generation_3
import memilio.simulation as mio
import matplotlib.pyplot as plt
import os 

path = os.getcwd()
path_data = os.path.join(path, "data")
path_output = os.path.join(path,"generated_data_mobility_3")
data = data_generation_3.generate_data(
    num_runs=1000,
    data_dir=path_data,
    output_path=path_output,
    input_width=5,
    label_width=90,
    start_date=mio.Date(2020, 10, 1),
    end_date=mio.Date(2021, 10, 31),
    mobility_file="commuter_mobility.txt",  # or commuter_mobility_2022.txt
    transform=True,
    save_data=True,
    sample=5, damping_method="classic", mobility_sigma=0.15
)