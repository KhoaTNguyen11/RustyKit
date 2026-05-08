import json
import numpy as np
import matplotlib.pyplot as plt

# 1. Load the JSON file
with open("mcs_results_2.json", "r") as f:
    data = json.load(f)

# 2. Extract 'time' values
times = [entry["time"] for entry in data if "time" in entry]
times_array = np.array(times)

# 3. Compute statistics
mean_time = np.mean(times_array)
median_time = np.median(times_array)
std_time = np.std(times_array)

# Calculate the first quartile (Q1)
q1 = np.percentile(times_array, 25)

# Calculate the second quartile (Q2 - median)
q2 = np.percentile(times_array, 50)

# Calculate the third quartile (Q3)
q3 = np.percentile(times_array, 75)

print(f"First Quartile (Q1): {q1}")
print(f"Second Quartile (Q2 - Median): {q2}")
print(f"Third Quartile (Q3): {q3}")

# 4. Plot the histogram
plt.figure(figsize=(8,5))
counts, bins, patches = plt.hist(times, bins=120, color='skyblue', edgecolor='black', alpha=0.7)


# 5. Annotate mean and median on the plot
plt.text(max(bins)*0.95, max(counts)*0.9, f"Mean: {mean_time:.2f}", color='red', ha='right', fontsize=12)
plt.text(max(bins)*0.95, max(counts)*0.8, f"Median: {median_time:.2f}", color='green', ha='right', fontsize=12)
plt.text(max(bins)*0.95, max(counts)*0.7, f"Std: {std_time:.2f}", color='orange', ha='right', fontsize=12)

plt.title("Distribution of Time Taken")
plt.xlabel("Time (seconds)")
plt.ylabel("Frequency")
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()
