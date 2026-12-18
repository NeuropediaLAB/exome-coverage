FROM nginx:alpine
COPY nginx-gzip.conf /etc/nginx/conf.d/gzip.conf
COPY web/ /usr/share/nginx/html/
EXPOSE 80
