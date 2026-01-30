using Qiskit
using Qiskit.C # lower-level C API functions
# using QiskitAer --- IGNORE ---



function apply_qft!(qc::QuantumCircuit, qubits::Vector{Int}; inverse::Bool=false)
    n = length(qubits)
    if inverse
        for i in 1:div(n, 2)
            qc.swap(qubits[i], qubits[n - i + 1])
        end
        for j in 1:n
            target = qubits[j]
            for k in 1:j-1
                angle = -π / 2.0^(j - k)
                qc.cp(angle, qubits[j - k], target)
            end
            qc.h(target)
        end
    else
        for j in reverse(1:n)
            target = qubits[j]
            qc.h(target)
            for k in 1:j-1
                angle = π / 2.0^(j - k)
                qc.cp(angle, qubits[k], target)
            end
        end
        for i in 1:div(n, 2)
            qc.swap(qubits[i], qubits[n - i + 1])
        end
    end
    qc
end

function apply_phase_loader!(qc::QuantumCircuit, phase::Vector{Int})
    for qubit in phase
        qc.h(qubit)
    end
    qc
end

function apply_phase_uncompute!(qc::QuantumCircuit, phase::Vector{Int})
    for qubit in reverse(phase)
        qc.h(qubit)
    end
    qc
end

function apply_system_loader!(qc::QuantumCircuit, system::Vector{Int})
    for qubit in system
        qc.h(qubit) # simple |b> placeholder
    end
    qc
end

function apply_controlled_evolution!(qc::QuantumCircuit, phase::Vector{Int}, system::Vector{Int}; inverse::Bool=false)
    if inverse
        for (idx, ctrl) in enumerate(reverse(phase))
            angle = -π / 2.0^(length(phase) - idx + 1)
            for target in reverse(system)
                qc.cp(angle, ctrl, target)
            end
        end
    else
        for (idx, ctrl) in enumerate(phase)
            angle = π / 2.0^idx
            for target in system
                qc.cp(angle, ctrl, target)
            end
        end
    end
    qc
end

function apply_ancilla_rotations!(qc::QuantumCircuit, phase::Vector{Int}, ancilla::Int)
    for (idx, ctrl) in enumerate(phase)
        theta = 2.0 * atan(1.0 / 2.0^(idx - 1))
        qc.cry(theta, ctrl, ancilla)
    end
    qc
end

function build_HHL_circuit(num_qubits)
    n = Int(num_qubits)
    total_qubits = 2 * n + 1
    qc = QuantumCircuit(total_qubits, n + 1)

    phase = collect(1:n)
    system = collect(n + 1:2 * n)
    ancilla = 2 * n + 1

    apply_system_loader!(qc, system)

    qc.barrier()

    apply_phase_loader!(qc, phase)

    qc.barrier()

    apply_controlled_evolution!(qc, phase, system)

    qc.barrier()

    apply_qft!(qc, phase; inverse=true)

    qc.barrier()

    apply_ancilla_rotations!(qc, phase, ancilla)

    qc.barrier()

    apply_qft!(qc, phase)

    apply_controlled_evolution!(qc, phase, system; inverse=true)

    apply_phase_uncompute!(qc, phase)

    qc.barrier()

    qc.measure(ancilla, n + 1)
    for (idx, target) in enumerate(system)
        qc.measure(target, idx)
    end

    qc
end

function build_QFT_circuit(num_qubits::Integer)
    qc = QuantumCircuit(num_qubits, num_qubits)
    for j in 1:num_qubits
        qc.h(j)
        for k in j+1:num_qubits
            angle = π / 2.0^(k - j)
            qc.crz(angle, k, j)
        end
    end
    for i in 1:div(num_qubits, 2)
        qc.swap(i, num_qubits - i + 1)
    end
    for j in 1:num_qubits
        qc.measure(j, j)
    end
    qc
    
end


using Qiskit

# Build circuits as part of Julia scientific workflows
function create_variational_circuit(params::Vector{Float64})
    qc = QuantumCircuit(4, 4)
    for (i, θ) in enumerate(params)
        qc.ry(θ, i)
    end
    # Add entangling layers
    for i in 1:3
        qc.cx(i, i+1)
    end
    return qc
end


qc = build_HHL_circuit(2)
@show qc.num_instructions

