"""OPCIONAL: toma datos reales de una cola RabbitMQ y los guarda en un CSV para el script MATLAB.
Usa la API HTTP del plugin de administración de RabbitMQ (puerto 15672). NO se probó contra un
broker real en este entorno; revisa usuario, contraseña y nombre de la cola.
Uso:  python rabbitmq_estadisticas.py mi_cola 60     (60 muestras, una por segundo)
Requiere:  pip install requests"""
import sys, time, csv, requests
cola = sys.argv[1] if len(sys.argv) > 1 else "elius_mensajes"
n = int(sys.argv[2]) if len(sys.argv) > 2 else 60
url = f"http://localhost:15672/api/queues/%2F/{cola}"      # %2F = vhost "/"
with open("rabbitmq_muestras.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["t_s", "mensajes_en_cola", "llegadas_por_s", "entregas_por_s"])
    for i in range(n):
        q = requests.get(url, auth=("guest", "guest"), timeout=5).json()
        st = q.get("message_stats", {})
        w.writerow([i, q.get("messages", 0), st.get("publish_details", {}).get("rate", 0), st.get("deliver_get_details", {}).get("rate", 0)])
        time.sleep(1)
print("Listo: rabbitmq_muestras.csv")
